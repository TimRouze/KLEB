#![allow(dead_code)]

mod bloom;
mod utils;
mod kmer;
mod lock;
mod parallel_bloom;
use clap::Parser;
use seq_io::fasta::Reader;
use seq_io::BaseRecord;
use std::sync::Mutex;
use std::error::Error;
use std::fs::File;
use std::io;
use::csv::Writer;
use::rayon::prelude::*;
use superbloom::{FrozenSuperBloom, MinimizerMode, SuperBloom, SuperBloomConfig};

/// K-mer size.
const K: u16 = 31;
/// superbloom's s-mer length. s < k only helps when querying the filter (findere), which
/// K-LEB never does; it would make bits record s-mer sharing instead of k-mer sharing and
/// bias the histogram. s = k inserts the k-mers themselves.
const S: u16 = K;
/// Bits per superbloom block (2^9 = 512), superbloom's default.
const BLOCK_SIZE_EXPONENT: u8 = 9;
/// Smallest filter superbloom accepts: 1024 shards of one 512-bit block.
const MIN_SIZE_EXPONENT: u8 = 19;
/// Largest filter accepted here (2^40 bits = 128 GiB per filter).
const MAX_SIZE_EXPONENT: u8 = 40;

#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Args {
    /// Input file of file (.txt)
    input: String,
    /// Output file (defaults to out.csv)
    #[arg(short, long, default_value_t = String::from("out.csv"))]
    output: String,
    /// Number of threads, i.e. files processed at the same time (defaults to 1)
    #[arg(short, long, default_value_t = 1)]
    threads: usize,
    /// Size of each filter, in billions of bits. Rounded to the nearest power of two.
    #[arg(short, long, default_value_t = 4.0)]
    memory: f32,
    /// Number of hashes per k-mer in the filters
    #[arg(short = 'H', long, default_value_t = 2)]
    hashes: usize,
    /// Minimizer length, used to group consecutive k-mers into the same block (must be < 31)
    #[arg(long, default_value_t = 21)]
    minimizer_size: u16,
}

fn main() {
    let args = Args::parse();
    if let Err(err) = run(args) {
        eprintln!("Error: {err}");
        std::process::exit(1);
    }
}

fn run(args: Args) -> Result<(), Box<dyn Error>> {
    let files = read_fof(&args.input)?;
    let nb_files = files.len();
    if nb_files == 0 {
        return Err("the input file of file is empty".into());
    }
    if nb_files > u16::MAX as usize {
        return Err(format!("at most {} input files are supported (u16 counters)", u16::MAX).into());
    }

    let config = SuperBloomConfig {
        k: K,
        m: args.minimizer_size,
        s: S,
        n_hashes: args.hashes,
        bit_vector_size_exponent: size_exponent(args.memory)?,
        block_size_exponent: BLOCK_SIZE_EXPONENT,
        minimizer_mode: MinimizerMode::Simd,
    };
    let filter_bits = 1u64 << config.bit_vector_size_exponent;
    println!(
        "Filter size: 2^{} bits ({:.2} Gbit, {:.2} GB per filter); counters: {:.2} GB",
        config.bit_vector_size_exponent,
        filter_bits as f64 / 1e9,
        filter_bits as f64 / 8e9,
        filter_bits as f64 * 2.0 / 1e9,
    );

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()?;

    let hist = process_files(&files, config)?;
    println!("All {} files have been read...\nWriting output...", nb_files);
    write_output(&hist, &args.output)?;
    Ok(())
}

/// Converts `-m` (billions of bits) to the nearest power-of-two exponent superbloom accepts.
fn size_exponent(memory: f32) -> Result<u8, Box<dyn Error>> {
    if !(memory > 0.0) {
        return Err("memory (-m) must be > 0".into());
    }
    let exponent = (memory as f64 * 1e9).log2().round();
    Ok(exponent.clamp(MIN_SIZE_EXPONENT as f64, MAX_SIZE_EXPONENT as f64) as u8)
}

/// Reads the file of files, skipping blank lines.
fn read_fof(path: &str) -> io::Result<Vec<String>> {
    Ok(utils::read_lines(path)?
        .collect::<io::Result<Vec<_>>>()?
        .into_iter()
        .map(|line| line.trim().to_string())
        .filter(|line| !line.is_empty())
        .collect())
}

/// Builds one filter per file (in parallel) and sums them into per-bit counters.
/// Returns `hist`, where `hist[c - 1]` is the number of filter bits set in exactly `c` files.
fn process_files(files: &[String], config: SuperBloomConfig) -> Result<Vec<u64>, Box<dyn Error>> {
    // Counters are laid out like the filters: one Vec per superbloom shard, one u16 per bit.
    // Each shard has its own lock, so threads aggregating different shards never wait.
    let counters: Vec<Mutex<Vec<u16>>> = SuperBloom::new(config)?
        .into_frozen()
        .shard_words()
        .map(|words| Mutex::new(vec![0u16; words.len() * 64]))
        .collect();

    files
        .par_iter()
        .enumerate()
        .try_for_each(|(file_idx, filename)| -> Result<(), String> {
            println!("{}", filename);
            let filter = index_file(filename, config).map_err(|err| format!("{filename}: {err}"))?;
            aggregate(&counters, &filter, file_idx);
            Ok(())
        })?;

    let mut hist = vec![0u64; files.len()];
    for shard in counters {
        for &count in shard.into_inner().unwrap().iter() {
            if count > 0 && count as usize <= files.len() {
                hist[count as usize - 1] += 1;
            }
        }
    }
    Ok(hist)
}

/// Inserts every k-mer of a (possibly compressed) FASTA file into a fresh superbloom filter.
/// Sequences are split on non-ACGT characters so that no k-mer spans an N.
fn index_file(filename: &str, config: SuperBloomConfig) -> Result<FrozenSuperBloom, Box<dyn Error>> {
    let mut filter = SuperBloom::new(config)?;
    // add_sequence is single-threaded; drop the 8-thread pool superbloom creates by default,
    // parallelism comes from processing several files at once.
    filter.clear_threads();

    let (reader, _compression) = niffler::get_reader(Box::new(File::open(filename)?))?;
    let mut fa_reader = Reader::new(reader);
    while let Some(record) = fa_reader.next() {
        let record = record?;
        let seq = record.full_seq();
        for fragment in seq.split(|nuc| !is_acgt(*nuc)) {
            if fragment.len() >= K as usize {
                filter.add_sequence(fragment)?;
            }
        }
    }
    Ok(filter.into_frozen())
}

#[inline]
fn is_acgt(nuc: u8) -> bool {
    matches!(nuc, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

/// Adds 1 to the counter of every bit set in `filter`.
/// Each thread starts on a different shard (based on `file_idx`) to limit lock contention.
fn aggregate(counters: &[Mutex<Vec<u16>>], filter: &FrozenSuperBloom, file_idx: usize) {
    let shards: Vec<&[u64]> = filter.shard_words().collect();
    let nb_shards = shards.len();
    let start = file_idx.wrapping_mul(97) % nb_shards;
    for i in 0..nb_shards {
        let shard_idx = (start + i) % nb_shards;
        let words = shards[shard_idx];
        if words.iter().all(|&w| w == 0) {
            continue;
        }
        let mut counts = counters[shard_idx].lock().unwrap();
        for (word_idx, &word) in words.iter().enumerate() {
            let mut bits = word;
            while bits != 0 {
                let bit = bits.trailing_zeros() as usize;
                let count = &mut counts[word_idx * 64 + bit];
                *count = count.saturating_add(1);
                bits &= bits - 1;
            }
        }
    }
}

fn write_output(hist: &[u64], output: &str) -> Result<(), Box<dyn Error>> {
    let mut wtr = Writer::from_path(output)?;
    let header: Vec<usize> = (1..=hist.len()).collect();
    wtr.serialize(header)?;
    wtr.serialize(hist)?;
    wtr.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::path::PathBuf;

    fn small_config() -> SuperBloomConfig {
        SuperBloomConfig {
            k: K,
            m: 21,
            s: S,
            n_hashes: 2,
            bit_vector_size_exponent: 22,
            block_size_exponent: BLOCK_SIZE_EXPONENT,
            minimizer_mode: MinimizerMode::Simd,
        }
    }

    fn random_dna(len: usize, mut state: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// Writes a multi-line FASTA (60 bp per line) and returns its path.
    fn write_fasta(name: &str, records: &[Vec<u8>]) -> String {
        let path: PathBuf = std::env::temp_dir().join(format!("kleb_test_{}_{name}.fa", std::process::id()));
        let mut file = File::create(&path).unwrap();
        for (i, seq) in records.iter().enumerate() {
            writeln!(file, ">seq{i}").unwrap();
            for line in seq.chunks(60) {
                file.write_all(line).unwrap();
                writeln!(file).unwrap();
            }
        }
        path.to_string_lossy().into_owned()
    }

    fn set_bits(filter: &FrozenSuperBloom) -> u64 {
        filter
            .shard_words()
            .map(|words| words.iter().map(|w| w.count_ones() as u64).sum::<u64>())
            .sum()
    }

    #[test]
    fn reverse_complement_files_share_all_bits() {
        let seq = random_dna(20_000, 42);
        let fwd = write_fasta("fwd", &[seq.clone()]);
        let rev = write_fasta("rev", &[revcomp(&seq)]);
        let hist = process_files(&[fwd.clone(), rev.clone()], small_config()).unwrap();
        let bits = set_bits(&index_file(&fwd, small_config()).unwrap());
        assert!(bits > 0);
        // Every bit set by one strand is set by the other one.
        assert_eq!(hist, vec![0, bits]);
    }

    #[test]
    fn kmers_do_not_span_n() {
        let left = random_dna(5_000, 1);
        let right = random_dna(5_000, 2);
        let mut with_n = left.clone();
        with_n.extend_from_slice(b"NNNNN");
        with_n.extend_from_slice(&right);

        let joined = write_fasta("with_n", &[with_n]);
        let split = write_fasta("split", &[left, right]);
        let a = index_file(&joined, small_config()).unwrap();
        let b = index_file(&split, small_config()).unwrap();
        for (wa, wb) in a.shard_words().zip(b.shard_words()) {
            assert_eq!(wa, wb);
        }
    }

    #[test]
    fn histogram_counts_files_per_bit() {
        let shared = random_dna(10_000, 7);
        let files: Vec<String> = (0..3)
            .map(|i| write_fasta(&format!("multi{i}"), &[shared.clone(), random_dna(10_000, 100 + i)]))
            .collect();
        let hist = process_files(&files, small_config()).unwrap();
        assert_eq!(hist.len(), 3);
        // Bits of the shared sequence are set in all three files.
        let shared_file = write_fasta("shared_only", &[shared]);
        let shared_bits = set_bits(&index_file(&shared_file, small_config()).unwrap());
        assert!(hist[2] >= shared_bits);
        assert!(hist[0] > 0);
    }

    #[test]
    fn size_exponent_rounds_to_nearest_power_of_two() {
        assert_eq!(size_exponent(4.0).unwrap(), 32); // 4e9 ~ 2^31.9
        assert_eq!(size_exponent(1.0).unwrap(), 30); // 1e9 ~ 2^29.9
        assert_eq!(size_exponent(1e-9).unwrap(), MIN_SIZE_EXPONENT);
        assert!(size_exponent(0.0).is_err());
    }
}
