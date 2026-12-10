# K-LEB

## K-mer Layers Estimation using Bloom filters

## Bird-eye view
Reads k-mers from files and inserts them in a [SuperBloom](https://crates.io/crates/superbloom) filter per file. Once every input file has been processed, the filters are aggregated bit by bit to get a count of k-mer presence per colors.
Outputs a CSV that can be used to generate a plot of k-mers abundances by color inside your data.

Note: the histogram counts filter **bits**, not k-mers (each k-mer sets a few bits, and distinct k-mers can share bits).

SuperBloom is vendored in `vendor/superbloom` (AGPL-3.0) with two patches: s-mers are hashed canonically (a k-mer and its reverse complement set the same bits), and the raw bit array is exposed (`FrozenSuperBloom::shard_words`).

## Compilation

```sh
git clone   https://github.com/TimRouze/UpSet
cargo build
```

## Usage

```sh
cargo r -r input_fof.txt
```
### Options

- ```-o``` or ```--output```: Output file (Default = out.csv)
- ```-t``` or ```--threads```: number of files processed in parallel (Default = 1)
- ```-m``` or ```--memory```: Size of each filter in billions of bits, rounded to the nearest power of two (Default = 4, i.e. 2^32 bits = 0.5 GB per filter). Peak memory ≈ threads × filter size + 2 bytes per bit for the counters (8.6 GB with the default).
- ```-H``` or ```--hashes```: number of hashes per k-mer (Default = 2)
- ```--minimizer-size```: minimizer length used to group k-mers into blocks, must be < 31 (Default = 21)

SuperBloom's s-mer length is fixed to s = k = 31: its findere-style s-mers only help when querying, which K-LEB never does, and s < k would make the histogram count s-mer sharing instead of k-mer sharing.
- ```-h``` or ```--help```: Display help

Building requires AVX2 (x86) or NEON (ARM): `.cargo/config.toml` sets `target-cpu=native`, so the binary only runs on CPUs with the same instruction set as the build machine.

## Acknowledgements
Many tanks to Igor Martayan who helped me discovering programming in rust and allowed me to re-use lots of code from this repo: [BRRR](https://www.github.com/imartayan/BRRR).
