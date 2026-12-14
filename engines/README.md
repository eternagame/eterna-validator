# Folding engines for the extended checker

`../check_design.py` picks the engine from the puzzle's `folder`. You build each engine yourself
from public source; this folder holds only small drivers and patches (no binaries: ViennaRNA's
licence does not allow redistribution). Set the environment variables shown.

| folder | states | engine | variables |
|---|---|---|---|
| Vienna | plain | stock ViennaRNA 1.8.5 `RNAfold` | `RNAFOLD_V1` |
| Vienna | ligand | ViennaRNA 1.8.5 + EternaJS patch, `vienna_site.c` | `VIENNA1_SITE`, `RNAEVAL_V1` |
| Vienna2 | plain | stock ViennaRNA 2.1.9 `RNAfold` | `RNAFOLD_V2` |
| Vienna2 | ligand | `vienna_site_sc.c` linked against ViennaRNA 2.4; stock 2.1.9 `RNAeval` | `VIENNA2_SITE`, `RNAEVAL_V2` |
| EternaFold | plain | stock EternaFold `contrafold`, Viterbi | `ETERNAFOLD`, `ETERNAFOLD_PARAMS` |
| EternaFoldThreshknot | pseudoknot | EternaFold posteriors + ThreshKnot (in Python) | same |
| LinearFoldE | plain | LinearFold built with EternaFold's weights | `LINEARFOLD_E` |
| RibonanzaNet-SS | plain, pseudoknot | RibonanzaNet + its SS weights (PyTorch), `rnet_ss.py` | `RIBONANZANET`, `RIBONANZANET_SS`, `RNET_PYTHON` |

A ligand (aptamer) state is scored by MFE with a bonus of `-0.6*ln(concentration/3)` kcal/mol
(-4.86 at the usual concentration of 10000) on the one interior loop that forms the binding site.

## Vienna 1 ligand states

```sh
# ViennaRNA 1.8.5 from https://www.tbi.univie.ac.at/RNA/#old , unpacked as ViennaRNA-1.8.5
# vienna1-eterna.patch from https://github.com/eternagame/EternaJS (lib/Vienna1/)
patch -t -p0 --forward < vienna1-eterna.patch      # one unrelated Makefile.PL hunk may be rejected
(cd ViennaRNA-1.8.5 && ./configure)
make -C ViennaRNA-1.8.5/lib libRNA.a CFLAGS="-O2 -w -Wno-error=implicit-int -Wno-error=int-conversion -Wno-error=implicit-function-declaration"
gcc -O2 -w -IViennaRNA-1.8.5/H vienna_site.c ViennaRNA-1.8.5/lib/libRNA.a -lm -o vienna1_site
export VIENNA1_SITE=$PWD/vienna1_site
```

Keep an unpatched 1.8.5 `RNAfold` and `RNAeval` for `RNAFOLD_V1` and `RNAEVAL_V1`.

## Vienna 2

For `RNAFOLD_V2` and `RNAEVAL_V2` use stock ViennaRNA 2.1.9
(https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_1_x/ViennaRNA-2.1.9.tar.gz). The game runs
ViennaRNA 2.1.8 patched to 2.1.9's energy parameters. Later versions usually agree, but not always:
2.4.18 returns a different structure from the game on at least one sequence where 2.1.9, 2.4.3 and
2.4.9 agree with it.

Ligand states also need the driver below. It links against ViennaRNA 2.4 or later and adds the
ligand bonus as a soft constraint, so no patch is needed.

```sh
gcc -O2 -w -I/path/to/ViennaRNA-2.4.18/src vienna_site_sc.c /path/to/libRNA.a -lm -lstdc++ -lpthread -o vienna2_site
export VIENNA2_SITE=$PWD/vienna2_site
```

## EternaFold and EternaFoldThreshknot

```sh
git clone https://github.com/eternagame/EternaFold && make -C EternaFold/src
export ETERNAFOLD=$PWD/EternaFold/src/contrafold
export ETERNAFOLD_PARAMS=$PWD/EternaFold/parameters/EternaFoldParams.v1
```

The game forbids hairpin loops shorter than 3 nt. Check that `EternaFold/src/Config.hpp` has
`C_MIN_HAIRPIN_LENGTH = 3` before building: it does from commit `eca26b0` (2020-10-31) on; the
game pins the older commit `62fbb1c` and sets the value in its own patch.

## LinearFoldE

```sh
git clone https://github.com/LinearFold/LinearFold && cd LinearFold
git reset --hard 05c9803ae700fc528c82e63cec12ec7c9d3b498a
cp /path/to/EternaFold/parameters/LinearFold/feature_weight_e.h src/Utils/feature_weight.h
g++ src/LinearFold.cpp -std=c++11 -O3 -Dis_cube_pruning -Dis_candidate_list -o linearfold_e
export LINEARFOLD_E=$PWD/linearfold_e
```

No source patch is needed for folding. The game calls LinearFold with beam size 100 and sharp
turns off (hairpin loops of at least 3 nt), which are also this binary's defaults; the checker
passes no options. EternaJS's `linearfold-eterna.patch` only changes the energy evaluation code
and which weights file is included.

## RibonanzaNet-SS

```sh
git clone https://github.com/Shujun-He/RibonanzaNet && git -C RibonanzaNet reset --hard efebd44e79615fb23f685971875e8903b04cbdce
# RibonanzaNet-SS.pt from https://www.kaggle.com/datasets/shujun717/ribonanzanet-weights/versions/7
python3 -m pip install torch einops pyyaml matplotlib
export RIBONANZANET=$PWD/RibonanzaNet
export RIBONANZANET_SS=/path/to/RibonanzaNet-SS.pt
export RNET_PYTHON=python3                # the python3 that has torch; default: the one running the checker
```

The commit and the weights are the ones EternaJS names in `lib/README.md`. SHA-256 of the
`RibonanzaNet-SS.pt` we used: `626060952368affbf61b78b532d6166387094754b68bc0553da376f2d2b00d56`.

`rnet_ss.py` runs the network on the CPU and hands the pair logits to the checker, which repeats
the game's steps in Python (EternaJS `RNet.ts`, `FoldUtil.hungarian`): sigmoid, pairs closer than
4 set to zero, a linear sum assignment with each base's unpaired probability on the diagonal, and
only assigned pairs that are above 0.5 and A-U, G-C or G-U are kept. Crossed pairs (pseudoknots)
come out of the same call, whatever the puzzle's state type. The dot-plot constraints
(`BPPF1...MIN`, `CLAMP_PROB_MIN`/`_MAX`) use the same probabilities, before the zeroing.

The game runs an ONNX export of this network in the browser (onnxruntime-web, WASM). Every
weight tensor of the file eternagame.org served on 2026-12-12 equals the one exported from the
weights above. On 133 made-up sequences of 30 to 242 nt, that file run under onnxruntime-web
1.20.1 (the game pins 1.18.0) followed by the game's own TypeScript gave the same structure as
this path every time; the two sets of logits differed by at most 1.1e-4. A pair whose logit is
that close to 0, or a constraint value that close to its limit, can come out differently.

The game's decoder has two defects the checker reproduces rather than repairs: it throws when
three or more assigned pairs chain through shared bases, and it can keep two pairs that share a
base. The checker reports such a sequence as failing (`no prediction`). Both need the assignment
to give some base two partners, and then the outcome can turn on the last bit of a probability,
which differs between JavaScript engines and Python. It did not happen on 433 made-up sequences.
