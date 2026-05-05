# Approximating Contribution in Misinformation Mitigation

This repository contains the implementation code for the paper **"Approximating Contribution in Misinformation Mitigation"**.



## Compilation

```bash
make
```

This will compile the code and generate the executable `algo`.

## Dataset Format

The dataset directory should contain the following files:

- `attribute.txt`: Contains graph statistics
  - Format: `n=<number_of_nodes>` and `m=<number_of_edges>`
- `graph_ic.inf`: Binary graph file containing edges and probabilities
  - Each edge is stored as a packed `(int source, int target, double probability)` triple, in native byte order. The number of triples must equal `m` declared in `attribute.txt`.
  - If you have a text edge list (e.g., `u v p` per line), convert it with the helper utility `el2bin` (Linux) included in this repo before running the algorithms.

Example dataset structure:
```
dataset/
  Facebook/
    attribute.txt
    graph_ic.inf
```

> The `results/` directory should exist before running any algorithm. 

## Arguments

### Required Arguments

- `-dataset <path>`: Path to the dataset directory
  - Example: `dataset/Facebook` 

- `-algo <algorithm>`: Algorithm to run
  - Options: `initialize`, `gen_ground_truth`, `gen_proxy_truth`, `VG_App`, `UNI`, `DEG`, `MIT`, `SF`

### Seed Configuration

- `-misNum <integer>`: Number of misinformation seeds (|S_M|)
- `-truNum <integer>`: Number of truth seeds (|S_T|)

### Propagation Parameters

- `-pm <double>`: Probability p_M (probability of being activated by misinformation campaign when conflict occurs)
  - Range: [0, 1]
  - Note: p_T = 1 - p_M (automatically computed)

- `-Del <double>`: Parameter Δ 
- `-Lam <double>`: Parameter Λ 

### Approximation Parameters

- `-epsilon <double>`: Approximation parameter ε (accuracy parameter)
  - Used in threshold function T(0, b, ε, δ)
  

- `-delta <double>`: Confidence parameter δ (failure probability)
  - Used in threshold function T(0, b, ε, δ)
  

## Algorithms

### 1. `initialize`
Generates initial seeds and observation data.

**What it does:**
- Generates misinformation seeds (S_M) based on out-degree
- Generates truth seeds (S_T) using RIS-based method
- Simulates propagation and generates observation file

**Required parameters:** `-dataset`, `-misNum`, `-truNum`, `-pm`, `-Del`, `-Lam`

**Output files** (all written under `<dataset>/`):
- `mis_seeds_<misNum>_<truNum>pm_<pm>lamda_<Lam>.txt`: Misinformation seed set (one node id per line).
- `tru_seeds_<misNum>_<truNum>pm_<pm>lamda_<Lam>.txt`: Truth seed set (one node id per line).
- `observation_<misNum>_<truNum>pm_<pm>lamda_<Lam>.txt`: Observation data. First line is `t_max`; each subsequent line is `<node>\t<campaign>\t<activation_time>` with `campaign ∈ {0=M, 1=T}`.

### 2. `gen_ground_truth`
Computes ground truth mitigation contributions (VG-App-based).

**What it does:**
- Runs VG-App algorithm multiple times
- Averages results to get ground truth estimates

**Required parameters:** All parameters from `initialize` plus `-epsilon`, `-delta`

**Output files:**
- `ground_truth_<misNum>_<truNum>...txt`: Ground truth contribution values

### 3. `gen_proxy_truth`
Computes the **reposting-based proxy ground truth** σ*(s).

**What it does:**
- Runs `K = 100,000` valid Monte Carlo cascades under the observation T using VG-Sampling.
- In each cascade, simulates users' reposting via label-propagation: each truth seed `s ∈ S_T` initializes its label as itself; whenever a non-seed node `v` is reached by truth-active in-neighbors, `v` uniformly picks one of their labels at random and inherits it.
- Per-realization mitigation credit `ρ_ω^v(S_T)` (= Δ for truth-active v, Λ for misinformation-active v under tie-break, conditional on `v` being M-reachable in the absence of `S_T`) is attributed entirely to v's label.
- Per-seed totals are averaged over all cascades to give σ*(s).

**Required parameters:** Same as `initialize` (`-dataset`, `-misNum`, `-truNum`, `-pm`, `-Del`, `-Lam`). 

**Output files:**
- `ground_truth_<misNum>_<truNum>...txt`: Proxy contribution values σ*(s) for each truth seed (written to the same path the evaluators consume, **overwriting any prior `ground_truth_*.txt`**).

### 4. `VG_App` (Main algorithm)

### 5. `UNI` (Baseline)

### 6. `DEG` (Baseline)

### 7. `MIT` (Baseline)

### 8. `SF` (Sampling-Free Baseline)
Analytical, non-sampling baseline that estimates contributions directly from the observation T via a topological-order DP on G[T].

**Required parameters:** All parameters



## Usage Examples

Both ground-truth modes write to the **same file** — `ground_truth_<misNum>_<truNum>...txt` — which is the file all evaluation algorithms (`VG_App`, `UNI`, `DEG`, `MIT`, `SF`) read to compute MSE. So switching between modes is just a matter of which generator you run last:

- **(A)** `gen_ground_truth` → writes the VG-App-based ground truth to `ground_truth_*.txt`
- **(B)** `gen_proxy_truth`  → writes the reposting-based proxy ground truth σ*(s) to `ground_truth_*.txt`



### Step 1: Initialize (Generate Seeds and Observation)

```bash
./algo -dataset dataset/Facebook/ -algo initialize -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5
```

### Step 2: Generate the ground truth (pick one)

#### (A) VG-App-based ground truth

The paper takes the `(0.1, 0.01)`-estimate as the default ground truth (Section 5.1), so the example below uses `-epsilon 0.1 -delta 0.01`:

```bash
./algo -dataset dataset/Facebook/ -algo gen_ground_truth -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.1 -delta 0.01
```

#### (B) Reposting-based proxy ground truth

```bash
./algo -dataset dataset/Facebook/ -algo gen_proxy_truth -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 
```

Either command produces `ground_truth_20_10pm_0.500000lamda_0.500000.txt` directly

### Step 3: Run the Algorithms

```bash
# Main algorithm
./algo -dataset dataset/Facebook/ -algo VG_App -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.2 -delta 0.1

# Baselines
./algo -dataset dataset/Facebook/ -algo MIT -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.2 -delta 0.1
./algo -dataset dataset/Facebook/ -algo SF  -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.2 -delta 0.1
./algo -dataset dataset/Facebook/ -algo UNI -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.2 -delta 0.1
./algo -dataset dataset/Facebook/ -algo DEG -misNum 20 -truNum 10 -pm 0.5 -Del 1 -Lam 0.5 -epsilon 0.2 -delta 0.1
```

Each call prints `MSE: <value>` measured against whichever `ground_truth_*.txt` is currently on disk. 

#### Per-run metrics file (`results/res_*`)

Each evaluator call also appends one tab-separated line to `results/res_<dataset>_algo=<algo>_seedsNUm=<misNum>_<truNum>_pm=<pm>_lamda=<Lam>` with five fields:

| column | meaning |
| ------ | ------- |
| `MSE`            | mean squared error of `σ̂` against the on-disk ground truth |
| `time`           | wall-clock runtime (seconds) of the evaluator |
| `sample_ratio`   | `log10(M₁) = -Σ_v log10(β_v γ_v)` — log-compression of the sample space achieved by VG-Sampling (Lemma 3.6 / Table 4) |
| `size_ratio`     | `M₂ = T(0, b_n, ε, δ) / max_s η_s` — bound-tightness ratio (Table 5) |
| `sampleNum`      | number of VG-Sampling rounds drawn (or `K` for proxy-truth) |




