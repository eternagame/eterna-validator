#!/usr/bin/env python3
"""Single source of truth for whether a design solves an Eterna puzzle.

A design passes when, as in the Eterna game (EternaJS src/eterna/constraints):
  SHAPE,k        predicted structure of state k == that state's target, pair for pair
                 (ViennaRNA 1.8.5 for folder Vienna/Vienna1, ViennaRNA 2.x for Vienna2;
                 see ENGINES below for ligand states and the other folders)
  locks          locked positions ('x') equal begin_sequence
  GC / AUMAX / GUMAX       pairs of that type in the MFE  <= value
  GCMIN / AU / GU / PAIRS  pairs of that type in the MFE  >= value
  CONSECUTIVE_X  longest run of base X  < value
  BPPF1TARGETMIN / BPPF1NATIVEMIN, CLAMP_PROB_MIN / _MAX, PSEUDOKNOT   RibonanzaNet-SS puzzles
                 only; see rnet_scores
Any other constraint name is an error, never silently ignored.

Binaries: $RNAFOLD_V1 (default ~/Dropbox/src/ViennaRNA-1.8.5/Progs/RNAfold) and $RNAFOLD_V2
(default `RNAfold` on PATH).

Usage:
  check_design.py PUZZLES.csv DESIGNS.tsv [--target-only] [--unique-mfe] [--out RESULTS.tsv]
PUZZLES.csv needs puzzle_id, folder, structure, constraints, locks, begin_sequence
(data/eterna_hard_all.csv or data/eterna100_player_constraints.csv), and for switch or ligand
puzzles a `states` column: the puzzle's Eterna "objective" JSON, one entry per state with
type (single | aptamer | pseudoknot), secstruct, and for aptamer states site, concentration,
fold_version. fetch_puzzles.py writes it. Without `states` the puzzle is one plain state.

ENGINES
  plain state      stock `RNAfold -T 37`.
  aptamer state    MFE with a bonus of -0.6*ln(concentration/3) kcal/mol on the one interior loop
                   that forms the ligand site, as EternaJS does. Needs $VIENNA1_SITE, the
                   vienna_site driver built against ViennaRNA 1.8.5 carrying EternaJS's patch
                   (validator/engines/README.md).
DESIGNS.tsv has columns puzzle_id, sequence (plus anything else, passed through).
--target-only checks SHAPE only (the original Eterna100 benchmark condition).
--unique-mfe additionally demands the target be the ONLY structure at the minimum free energy.
"""
import argparse, csv, json, math, os, re, shlex, string, subprocess, sys, tempfile
from pathlib import Path

RNAFOLD = {
    1: os.environ.get('RNAFOLD_V1', str(Path.home() / 'Dropbox/src/ViennaRNA-1.8.5/Progs/RNAfold')),
    2: os.environ.get('RNAFOLD_V2', 'RNAfold'),
}
# --unique-mfe only. Both must be ViennaRNA 2.x, even for a Vienna 1 puzzle: 1.8.5's subopt.c
# forces dangles=2 while its RNAfold uses dangles=1, so 1.8.5's own RNAsubopt enumerates the
# wrong window and silently misses structures that tie under the Vienna 1 model.
RNASUBOPT = os.environ.get('RNASUBOPT', 'RNAsubopt')
RNAEVAL = os.environ.get('RNAEVAL', 'RNAeval')
TURNER1999 = os.environ.get('TURNER1999_PAR')          # misc/rna_turner1999.par from a 2.x source tree
# Ligand (aptamer) states. SITE_FOLD: the vienna_site driver for each engine.
SITE_FOLD = {1: os.environ.get('VIENNA1_SITE'), 2: os.environ.get('VIENNA2_SITE')}
SITE_ARGS = {v: shlex.split(os.environ.get(f'VIENNA{v}_SITE_ARGS', '')) for v in (1, 2)}
ENGINE_EVAL = {1: os.environ.get('RNAEVAL_V1', str(Path(RNAFOLD[1]).with_name('RNAeval'))),
               2: os.environ.get('RNAEVAL_V2', 'RNAeval')}
# EternaFold: the stock `contrafold` binary from github.com/eternagame/EternaFold and its
# parameters/EternaFoldParams.v1.
ETERNAFOLD = os.environ.get('ETERNAFOLD', 'contrafold')
ETERNAFOLD_PARAMS = os.environ.get('ETERNAFOLD_PARAMS')
# LinearFoldE: github.com/LinearFold/LinearFold built with EternaFold's feature weights.
LINEARFOLD_E = os.environ.get('LINEARFOLD_E')
# RibonanzaNet-SS: a clone of github.com/Shujun-He/RibonanzaNet and the RibonanzaNet-SS.pt weights,
# run by engines/rnet_ss.py under RNET_PYTHON, a python3 that has torch.
RIBONANZANET = os.environ.get('RIBONANZANET')
RIBONANZANET_SS = os.environ.get('RIBONANZANET_SS')
RNET_PYTHON = os.environ.get('RNET_PYTHON', sys.executable)
OPEN, CLOSE = '([{<' + string.ascii_lowercase, ')]}>' + string.ascii_uppercase   # as EternaJS writes them
CANONICAL = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}
MAX_PAIRS = {'GC': 'GC', 'AUMAX': 'AU', 'GUMAX': 'GU'}
MIN_PAIRS = {'GCMIN': 'GC', 'AU': 'AU', 'GU': 'GU', 'PAIRS': 'ANY'}
# Constraints on the dot plot (RibonanzaNet-SS only): minimum F1 of the pair probabilities against
# the target or the predicted ('native') structure, PKMASK for its crossed pairs alone.
MIN_F1 = ('BPPF1TARGETMIN', 'BPPF1NATIVEMIN', 'BPPF1TARGETPKMASKMIN', 'BPPF1NATIVEPKMASKMIN')
CLAMP_PROB = ('CLAMP_PROB_MIN', 'CLAMP_PROB_MAX')
TIE = 0.005                                            # kcal/mol; energies are reported to the cent
WINDOWS = (0.3, 1.0, 2.0, 4.0)                         # widened until the enumeration is certified
MAX_CANDS = 400_000                                    # give up rather than exhaust memory
ENERGY = re.compile(r'^([.()]+)\s+\(\s*(-?[\d.]+)\)\s*$', re.M)


def engine(folder):
    if folder in ('Vienna', 'Vienna1'):
        return 1
    if folder == 'Vienna2':
        return 2
    if folder in OTHER_ENGINES:
        return folder
    raise ValueError(f'unsupported folder {folder!r}')


def fold(seqs, version):
    """MFE structures for seqs with stock RNAfold -T 37, one process per call."""
    if not seqs:
        return []
    nops = '-noPS' if version == 1 else '--noPS'
    with tempfile.TemporaryDirectory() as tmp:  # 1.8.5 can still drop rna.ps in cwd
        out = subprocess.run([RNAFOLD[version], '-T', '37', nops], input='\n'.join(seqs) + '\n',
                             capture_output=True, text=True, cwd=tmp, check=True,
                             timeout=60 + len(seqs)).stdout
    structs = [m.group(1) for m in re.finditer(r'^([.()]+)\s+\(\s*-?[\d.]+\)\s*$', out, re.M)]
    if len(structs) != len(seqs):
        raise RuntimeError(f'RNAfold returned {len(structs)} structures for {len(seqs)} sequences')
    return structs


def pair_table(struct):
    """Partner of every position (-1 if unpaired). Reads pseudoknot brackets ()[]{}<> aA..zZ too."""
    pt, stacks = [-1] * len(struct), {c: [] for c in OPEN}
    for j, c in enumerate(struct):
        if c in OPEN:
            stacks[c].append(j)
        elif c in CLOSE:
            stack = stacks[OPEN[CLOSE.index(c)]]
            if not stack:
                raise ValueError(f'unbalanced structure {struct!r}')
            i = stack.pop()
            pt[i], pt[j] = j, i
        elif c != '.':
            raise ValueError(f'bad structure character {c!r}')
    if any(stacks.values()):
        raise ValueError(f'unbalanced structure {struct!r}')
    return pt


def puzzle_states(puzzle):
    """The puzzle's states, EternaJS 'objective' entries; one plain state if none are given."""
    raw = puzzle.get('states')
    return (json.loads(raw) if raw else None) or [{'type': 'single', 'secstruct': puzzle['structure']}]


def site_loop(site):
    """(i, p, j, q), 1-based, the interior loop closed by (i,j) with inner pair (p,q), when the
    site is exactly two runs of consecutive bases; else None (EternaJS then takes the old path)."""
    runs = [[site[0]]]
    for b in site[1:]:
        if b - runs[-1][-1] == 1:
            runs[-1].append(b)
        else:
            runs.append([b])
    if len(runs) != 2:
        return None
    return runs[0][0] + 1, runs[0][-1] + 1, runs[1][-1] + 1, runs[1][0] + 1


def site_bonus(state):
    """Ligand bonus in 0.01 kcal/mol, negative when it stabilises (EternaJS Puzzle.ts, Kd = 3)."""
    return -0.6 * math.log(state['concentration'] / 3) * 100


def site_fold(jobs, version):
    """jobs: [(seq, (i, p, j, q), bonus)] -> structures, from the patched engine."""
    if not jobs:
        return []
    if not SITE_FOLD[version]:
        sys.exit(f'ligand states on a Vienna {version} puzzle need VIENNA{version}_SITE set to the '
                 'vienna_site driver (validator/engines/README.md)')
    # EternaJS hands -bonus to a C int: truncated toward zero, so 486.71 becomes 486.
    lines = [f'{seq} {i} {p} {j} {q} {int(-bonus)}' for seq, (i, p, j, q), bonus in jobs]
    out = subprocess.run([SITE_FOLD[version]] + SITE_ARGS[version], input='\n'.join(lines) + '\n', capture_output=True,
                         text=True, check=True, timeout=60 + 5 * len(jobs)).stdout.split('\n')
    structs = [l.split()[0] for l in out if l.strip()]
    if len(structs) != len(jobs):
        raise RuntimeError(f'{SITE_FOLD[version]} returned {len(structs)} structures for {len(jobs)} jobs')
    return structs


def energies(seq, structs, version):
    """Engine free energies (kcal/mol) of structs on seq, from stock RNAeval."""
    with tempfile.TemporaryDirectory() as tmp:
        out = subprocess.run([ENGINE_EVAL[version], '-T', '37'], cwd=tmp, check=True, text=True,
                             input=''.join(f'{seq}\n{s}\n' for s in structs), capture_output=True).stdout
    es = [float(m.group(2)) for m in ENERGY.finditer(out)]
    if len(es) != len(structs):
        raise RuntimeError(f'RNAeval returned {len(es)} energies for {len(structs)} structures')
    return es


# Backwards compatibility: older puzzles store ligand states in a format the game scores by the
# rule below instead of the interior-loop bonus. Kept so that those puzzles score as in the game.
def old_site_fold(seq, state, native, version):
    """EternaJS Vienna.foldSequenceWithBindingSiteOld: no search, just the better of the plain MFE
    and the target with its unformable pairs removed, each given the bonus if it holds the site.
    Used when fold_version < 2 or the site is not two runs."""
    tpt, npt = pair_table(state['secstruct']), pair_table(native)
    sat = [p if p >= 0 and seq[i] + seq[p] in CANONICAL else -1 for i, p in enumerate(tpt)]
    sat_struct = ''.join('.' if p < 0 else '(' if p > i else ')' for i, p in enumerate(sat))
    e_native, e_sat = (round(e * 100) for e in energies(seq, [native, sat_struct], version))
    bonus = site_bonus(state)
    site = [b for b in state['site'] if 0 <= b < len(seq)]   # EternaJS ignores out-of-range bases
    if all(tpt[b] == npt[b] for b in site):
        e_native += bonus
    if all(tpt[b] == sat[b] for b in site):
        e_sat += bonus
    return sat_struct if e_sat < e_native else native


def predict_vienna(items, version):
    """items: [(seq, states)] -> for each, the predicted structure of every state."""
    seqs = sorted({seq for seq, _ in items})
    mfe = dict(zip(seqs, fold(seqs, version)))
    jobs, where, out = [], [], []
    for n, (seq, states) in enumerate(items):
        out.append([])
        for k, st in enumerate(states):
            if st['type'] == 'single':
                out[n].append(mfe[seq])
            elif st['type'] == 'aptamer':
                loop = site_loop(st['site']) if st.get('fold_version', 1) >= 2 else None
                if loop:
                    jobs.append((seq, loop, site_bonus(st)))
                    where.append((n, k))
                    out[n].append(None)
                else:
                    out[n].append(old_site_fold(seq, st, mfe[seq], version))
            else:
                raise ValueError(f'state type {st["type"]!r} not supported on a Vienna puzzle')
    for (n, k), s in zip(where, site_fold(jobs, version)):
        out[n][k] = s
    return out


def eternafold(seq, posteriors=False):
    """Viterbi structure of seq under EternaFold, or its pair posteriors [(i, j, p)], 1-based."""
    if not ETERNAFOLD_PARAMS:
        sys.exit('EternaFold puzzles need ETERNAFOLD_PARAMS set to parameters/EternaFoldParams.v1 '
                 '(and ETERNAFOLD to the contrafold binary) from github.com/eternagame/EternaFold')
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, 'seq.fa').write_text(f'>seq\n{seq}\n')
        mode = ['--posteriors', '0.00001', 'post.txt'] if posteriors else ['--viterbi']
        out = subprocess.run([ETERNAFOLD, 'predict', 'seq.fa', '--params', ETERNAFOLD_PARAMS] + mode,
                             cwd=tmp, capture_output=True, text=True, check=True, timeout=3600).stdout
        if not posteriors:
            lines = out.strip().split('\n')
            if len(lines) < 4 or len(lines[-1]) != len(seq):
                raise RuntimeError(f'could not parse contrafold output: {out[-200:]!r}')
            return lines[-1]
        bpps = []
        for line in Path(tmp, 'post.txt').read_text().splitlines():
            f = line.split()
            bpps += [(int(f[0]), int(t.split(':')[0]), float(t.split(':')[1])) for t in f[2:]]
        return bpps


def threshknot(bpps, n, theta=0.15, max_iterations=3, min_len_helix=2):
    """EternaJS FoldUtil.threshknot (ported from arnie): repeatedly take every pair that is the
    most probable partner of both its bases and above theta; then drop helices shorter than
    min_len_helix. Pseudoknots allowed. Returns the partner table."""
    chosen, iteration, new = [], 0, 1
    while new and iteration <= max_iterations:
        used = {b for bp in chosen for b in bp}
        pmax = [0.0] * (n + 1)
        for i, j, p in bpps:
            if i not in used and j not in used:
                pmax[i], pmax[j] = max(pmax[i], p), max(pmax[j], p)
        current = [(i, j) for i, j, p in bpps if p == pmax[i] and p == pmax[j] and p > theta]
        new = len(current)
        iteration += 1
        if not (new and iteration > max_iterations):     # EternaJS discards this last batch
            chosen += current
    pt = [-1] * n
    for i, j in sorted(chosen):
        pt[i - 1], pt[j - 1] = j - 1, i - 1
    def stacked(i, j):
        return (i > 0 and j + 1 < n and pt[i - 1] == j + 1) or (j - 1 > i + 1 and pt[i + 1] == j - 1)
    keep = [(i, j) for i, j in enumerate(pt) if j > i and (min_len_helix < 2 or stacked(i, j))]
    out = [-1] * n
    for i, j in keep:
        out[i], out[j] = j, i
    return out


def brackets(pt):
    """Dot-bracket string for a partner table, giving crossing helices their own bracket type."""
    out, levels = ['.'] * len(pt), []                     # levels: pairs already drawn per bracket
    for i, j in enumerate(pt):
        if j > i:
            for k in range(len(OPEN)):
                if k == len(levels):
                    levels.append([])
                if not any(a < i < b < j or i < a < j < b for a, b in levels[k]):
                    levels[k].append((i, j))
                    out[i], out[j] = OPEN[k], CLOSE[k]
                    break
            else:
                raise ValueError('structure needs more bracket types than there are')
    return ''.join(out)


def predict_eternafold(items, folder):
    """items: [(seq, states)] -> for each, the predicted structure of every state."""
    out = []
    for seq, states in items:
        out.append([])
        for st in states:
            if st['type'] == 'single':
                out[-1].append(eternafold(seq))
            elif st['type'] == 'pseudoknot' and folder == 'EternaFoldThreshknot':
                out[-1].append(brackets(threshknot(eternafold(seq, posteriors=True), len(seq))))
            else:
                raise ValueError(f'state type {st["type"]!r} not supported on a {folder} puzzle')
    return out


def predict_linearfold_e(items, folder):
    """items: [(seq, states)] -> for each, the predicted structure of every state.
    Beam size 100 and sharp turns disallowed, the binary's defaults and EternaJS's settings."""
    if not LINEARFOLD_E:
        sys.exit('LinearFoldE puzzles need LINEARFOLD_E set (validator/engines/README.md)')
    if any(st['type'] != 'single' for _, states in items for st in states):
        raise ValueError('only plain states are supported on a LinearFoldE puzzle')
    seqs = sorted({seq for seq, _ in items})
    out = subprocess.run([LINEARFOLD_E], input='\n'.join(seqs) + '\n', capture_output=True,
                         text=True, check=True, timeout=600 + 60 * len(seqs)).stdout
    structs = [m.group(1) for m in re.finditer(r'^([.()]+) \(-?[\d.]+\)\s*$', out, re.M)]
    if len(structs) != len(seqs):
        raise RuntimeError(f'linearfold returned {len(structs)} structures for {len(seqs)} sequences')
    mfe = dict(zip(seqs, structs))
    return [[mfe[seq]] * len(states) for seq, states in items]


def linear_sum_assignment(cost):
    """EternaJS FoldUtil.linearSumAssignment (ported from SciPy): the column given to each row of
    a square cost matrix, with the game's tie-breaking."""
    n = len(cost)
    u, v, path, col4row, row4col = [0.0] * n, [0.0] * n, [-1] * n, [-1] * n, [-1] * n
    for cur in range(n):
        i, min_val, remaining = cur, 0.0, list(range(n - 1, -1, -1))
        SR, SC, shortest, sink = [False] * n, [False] * n, [math.inf] * n, -1
        while sink == -1:
            index, lowest, SR[i] = -1, math.inf, True
            for it, j in enumerate(remaining):
                r = min_val + cost[i][j] - u[i] - v[j]
                if r < shortest[j]:
                    path[j], shortest[j] = i, r
                if shortest[j] < lowest or (shortest[j] == lowest and row4col[j] == -1):
                    lowest, index = shortest[j], it
            min_val = lowest
            j = remaining[index]
            if row4col[j] == -1:
                sink = j
            else:
                i = row4col[j]
            SC[j] = True
            remaining[index] = remaining[-1]
            remaining.pop()
        u[cur] += min_val
        for i in range(n):
            if SR[i] and i != cur:
                u[i] += min_val - shortest[col4row[i]]
        for j in range(n):
            if SC[j]:
                v[j] -= min_val - shortest[j]
        j = sink
        while True:
            i = path[j]
            row4col[j] = i
            col4row[i], j = j, col4row[i]
            if i == cur:
                break
    return col4row


def rnet_dotplot(logits):
    """EternaJS RNet.getDotPlot: p[i][j] for i <= j (0 below the diagonal), the sigmoid of the
    model's logits; logits[i] holds columns i..n-1."""
    return [[0.0] * i + [1 / (1 + math.e ** -x) for x in row] for i, row in enumerate(logits)]


def rnet_fold(p, seq):
    """EternaJS RNet.foldSequence: FoldUtil.hungarian (theta 0.5, minLenHelix 1) on the dot plot
    with pairs closer than 4 zeroed. Pseudoknots allowed. Returns the partner table, or None where
    the game's own code fails: it throws on a chain of three or more conflicting assignments, and
    it can keep two pairs that share a base, which no target structure can equal."""
    n = len(seq)
    d = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 4, n):
            d[i][j] = d[j][i] = p[i][j]
    cost = [[-x for x in row] for row in d]
    for i in range(n):                                    # diagonal: probability of being unpaired
        punp = 1.0
        for x in d[i]:
            punp -= min(x, punp)
        cost[i][i] = -punp
    todo = list(dict.fromkeys((min(i, j), max(i, j)) for i, j in enumerate(linear_sum_assignment(cost))
                              if d[i][j] > 0.5 and i != j and seq[i] + seq[j] in CANONICAL))
    chosen = []
    while todo:                                           # the assignment need not be symmetric
        chain = [todo.pop()]
        for end, grow in ((0, lambda bp: chain.insert(0, bp)), (-1, chain.append)):
            nt = chain[end][0]
            while True:
                conflict = next((bp for bp in todo if nt in bp), None)
                if conflict is None:
                    break
                grow(conflict)
                todo.remove(conflict)
                nt = conflict[0] if conflict[0] != nt else conflict[1]
        if len(chain) > 2:
            return None
        if len(chain) == 2:                               # keep the likelier pair, else the shorter
            (a, b), (c, e) = chain
            chain = chain[:1] if d[a][b] > d[c][e] or (d[a][b] == d[c][e] and b - a <= e - c) else chain[1:]
        chosen += chain
    pt = [-1] * n
    for i, j in chosen:
        if pt[i] >= 0 or pt[j] >= 0:
            return None
        pt[i], pt[j] = j, i
    return pt


def bpp_f1(pt, p):
    """EternaJS FoldUtil.bppConfidence(...).f1: expected F1 of structure pt under the dot plot p."""
    if not any(j >= 0 for j in pt):
        return 0.0
    tp = fn = fp = 1e-6
    for i, row in enumerate(p):
        for j in range(i + 1, len(pt)):
            if pt[i] == j:
                tp += row[j]
                fn += 1 - row[j]
            else:
                fp += row[j]
    return (2 * tp) / (2 * tp + fp - 1e-6 + fn)


def crossed_pairs(pt):
    """EternaJS SecStruct.getCrossedPairs: pt with only the pairs that cross another pair."""
    pairs = [(i, j) for i, j in enumerate(pt) if j > i]
    out = [-1] * len(pt)
    for a, b in pairs:
        if any(a < c < b < e or c < a < e < b for c, e in pairs):
            out[a], out[b] = b, a
    return out


def pk_masked_f1(pt, p):
    """EternaJS FoldUtil.pkMaskedBppConfidence(...).f1: bpp_f1 of the crossed pairs of pt, with
    the probabilities of pairs between two bases outside them zeroed."""
    c = crossed_pairs(pt)
    return bpp_f1(c, [[x if c[i] >= 0 or c[j] >= 0 else 0.0 for j, x in enumerate(row)]
                      for i, row in enumerate(p)])


def clamp_prob(clamp, p):
    """EternaJS ClampProbabilityConstraint: summed probability of pairs between the two base sets
    of a clamp, each a flat list of inclusive 0-based ranges [from, to, from, to, ...]."""
    a, b = ({k for lo, hi in zip(r[0::2], r[1::2]) for k in range(lo, hi + 1)} if len(r) % 2 == 0 else set()
            for r in clamp)
    return sum(x for i, row in enumerate(p) for j, x in enumerate(row)
               if j >= i and ((i in a and j in b) or (j in a and i in b)))


def rnet_scores(pt, target, clamps, p):
    """What the dot-plot constraints test, from the unmodified dot plot p as in EternaJS UndoBlock."""
    return {'BPPF1TARGETMIN': bpp_f1(target, p), 'BPPF1NATIVEMIN': bpp_f1(pt, p),
            'BPPF1TARGETPKMASKMIN': pk_masked_f1(target, p), 'BPPF1NATIVEPKMASKMIN': pk_masked_f1(pt, p),
            'CLAMP_PROB': [clamp_prob(c, p) for c in clamps]}


class Scored(list):
    """A design's predicted structures, plus `scores` for the dot-plot constraints."""


def predict_ribonanzanet(items, folder):
    """items: [(seq, states)] -> for each, the predicted structure of every state, with `scores`;
    an empty list where the game's code fails to fold the sequence (see rnet_fold)."""
    if not (RIBONANZANET and RIBONANZANET_SS):
        sys.exit('RibonanzaNet-SS puzzles need RIBONANZANET and RIBONANZANET_SS set (validator/engines/README.md)')
    if any(len(states) != 1 or states[0]['type'] not in ('single', 'pseudoknot') for _, states in items):
        raise ValueError('only single-state puzzles are supported on a RibonanzaNet-SS puzzle')
    proc = subprocess.Popen([RNET_PYTHON, str(Path(__file__).parent / 'engines' / 'rnet_ss.py'),
                             RIBONANZANET, RIBONANZANET_SS], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    proc.stdin.write('\n'.join(seq for seq, _ in items) + '\n')
    proc.stdin.close()
    out = []
    for (seq, states), line in zip(items, proc.stdout):   # one line at a time: the logits are large
        p = rnet_dotplot(json.loads(line))
        pt = rnet_fold(p, seq)
        out.append(Scored([brackets(pt)] if pt else []))
        if pt:
            out[-1].scores = rnet_scores(pt, pair_table(states[0]['secstruct']), states[0].get('clamps', []), p)
    if proc.wait() or len(out) != len(items):
        raise RuntimeError(f'rnet_ss.py returned {len(out)} predictions for {len(items)} sequences')
    return out


OTHER_ENGINES = {'EternaFold': predict_eternafold, 'EternaFoldThreshknot': predict_eternafold,
                 'LinearFoldE': predict_linearfold_e,
                 'RibonanzaNet-SS': predict_ribonanzanet}


def model_flags(version, dangles):
    """Flags that put a ViennaRNA 2.x binary on the model this puzzle's engine actually uses."""
    if version == 2:
        return [f'-d{dangles}', '-T', '37']
    if not TURNER1999:
        sys.exit('--unique-mfe on a Vienna 1 puzzle needs TURNER1999_PAR set to '
                 'misc/rna_turner1999.par from a ViennaRNA 2.x source tree')
    return [f'-d{dangles}', '-T', '37', '-P', TURNER1999]


def reference_energy(seq, version):
    """The MFE energy the benchmark's own engine reports, which the enumeration must reach."""
    nops = '-noPS' if version == 1 else '--noPS'
    with tempfile.TemporaryDirectory() as tmp:
        out = subprocess.run([RNAFOLD[version], '-T', '37', nops], input=seq + '\n',
                             capture_output=True, text=True, cwd=tmp, check=True).stdout
    m = list(ENERGY.finditer(out))
    if not m:
        raise RuntimeError(f'could not parse RNAfold output for {seq[:20]}...')
    return float(m[-1].group(2))


def cooptimal_count(seq, version):
    """(n_tied, certified). n_tied is meaningful only when certified is True.

    RNAsubopt enumerates a window around the MFE and RNAeval re-scores every candidate on the
    puzzle's own model, so ties are counted exactly. Generation always uses dangles=2: RNAsubopt
    does not correctly support dangles=1 -- it warns "backtracking failed in repeat" and silently
    omits structures, sometimes the MFE itself. The window is widened until the re-scored minimum
    independently reaches reference_energy; that agreement is the completeness certificate. Never
    inject the known MFE into the candidate list, which would mask an incomplete enumeration.
    """
    e_ref = reference_energy(seq, version)
    score_flags = model_flags(version, 1 if version == 1 else 2)
    for w in WINDOWS:
        with tempfile.TemporaryDirectory() as tmp:
            gen = subprocess.run([RNASUBOPT, '-e', str(w)] + model_flags(version, 2),
                                 input=seq + '\n', capture_output=True, text=True,
                                 cwd=tmp, check=True).stdout
            cands = [l.split()[0] for l in gen.splitlines()[1:] if l.strip()]
            cands = [c for c in cands if len(c) == len(seq) and not set(c) - set('.()')]
            if not cands or len(cands) > MAX_CANDS:
                return len(cands), False
            out = subprocess.run([RNAEVAL] + score_flags,
                                 input=''.join(f'{seq}\n{c}\n' for c in cands),
                                 capture_output=True, text=True, cwd=tmp, check=True).stdout
        es = [(m.group(1), float(m.group(2))) for m in ENERGY.finditer(out)]
        if len(es) != len(cands):
            raise RuntimeError(f'{RNAEVAL} returned {len(es)} energies for {len(cands)} structures')
        emin = min(e for _, e in es)
        if abs(emin - e_ref) < TIE:
            return len({s for s, e in es if abs(e - emin) < TIE}), True
        if emin < e_ref - TIE:
            raise RuntimeError(f'{RNASUBOPT} found {emin} below the reference MFE {e_ref}')
    return -1, False


def pair_counts(seq, struct):
    counts = {'GC': 0, 'AU': 0, 'GU': 0, 'ANY': 0}
    for i, j in enumerate(pair_table(struct)):
        if j > i:
            key = {'CG': 'GC', 'AU': 'AU', 'GU': 'GU'}.get(''.join(sorted(seq[i] + seq[j])), 'other')
            counts[key] = counts.get(key, 0) + 1
            counts['ANY'] += 1
    return counts


def longest_run(seq, base):
    return max((len(m) for m in re.findall(f'{base}+', seq)), default=0)


def parse_constraints(constraints, n_states=1):
    """Strict parser shared with the solver wrappers: [(name, int value)]; raises on anything odd.
    The value is a float for the BPPF1 constraints and (probability, clamp index) for CLAMP_PROB."""
    c = [t.strip() for t in constraints.split(',')] if constraints else []
    if len(c) % 2:
        raise ValueError(f'odd number of tokens in constraint string {constraints!r}')
    out = []
    for name, value in zip(c[0::2], c[1::2]):
        if not (name == 'SHAPE' or name in MAX_PAIRS or name in MIN_PAIRS or name in MIN_F1
                or name in CLAMP_PROB or name == 'PSEUDOKNOT' or re.fullmatch(r'CONSECUTIVE_[ACGU]', name)):
            raise ValueError(f'unknown constraint {name!r}')
        number = r'\d+(\.\d+)?'
        if not re.fullmatch(number if name in MIN_F1 else number + r'\|\d+' if name in CLAMP_PROB else r'\d+', value):
            raise ValueError(f'bad value {value!r} for {name}')
        if name in MIN_F1:
            out.append((name, float(value)))
            continue
        if name in CLAMP_PROB:
            out.append((name, (float(value.split('|')[0]), int(value.split('|')[1]))))
            continue
        if name == 'SHAPE' and int(value) >= n_states:
            raise ValueError(f'SHAPE,{value} names a state the puzzle does not have')
        out.append((name, int(value)))
    return out


def validate_puzzle(puzzle):
    """Raise ValueError unless the puzzle record is well formed."""
    t, locks, begin = puzzle['structure'], puzzle['locks'], puzzle['begin_sequence']
    pid = puzzle['puzzle_id']
    if not (len(t) == len(locks) == len(begin)):
        raise ValueError(f'{pid}: structure/locks/begin_sequence lengths {len(t)}/{len(locks)}/{len(begin)}')
    if set(locks) - set('ox') or set(begin) - set('ACGU'):
        raise ValueError(f'{pid}: bad alphabet in locks or begin_sequence')
    states = puzzle_states(puzzle)
    for st in states:
        if len(st['secstruct']) != len(t):
            raise ValueError(f'{pid}: a state target has length {len(st["secstruct"])}, not {len(t)}')
        pair_table(st['secstruct'])
        if st['type'] == 'single' and set(st['secstruct']) - set('.()'):
            raise ValueError(f'{pid}: the target has pseudoknot brackets but no pseudoknot state '
                             '(is the states column missing?)')
        if st.get('structure_constrained_bases'):
            raise ValueError(f'{pid}: structure_constrained_bases (shape checked on some bases only) is not supported')
    for name, v in parse_constraints(puzzle['constraints'], len(states)):
        if name in MIN_F1 + CLAMP_PROB + ('PSEUDOKNOT',) and engine(puzzle['folder']) != 'RibonanzaNet-SS':
            raise ValueError(f'{pid}: {name} is only supported on a RibonanzaNet-SS puzzle')
        if name in CLAMP_PROB and v[1] >= len(states[0].get('clamps', [])):
            raise ValueError(f'{pid}: {name} names a clamp the puzzle does not have')
        if name == 'PSEUDOKNOT' and states[0]['type'] != 'pseudoknot':
            raise ValueError(f'{pid}: PSEUDOKNOT on a puzzle that does not fold with pseudoknots')
    engine(puzzle['folder'])


def failures(puzzle, seq, preds, target_only=False):
    """List of human-readable reasons the design fails; empty list means solved.
    preds: the predicted structure of each state ([] if the sequence could not be folded)."""
    validate_puzzle(puzzle)
    target = puzzle['structure']
    if len(seq) != len(target) or set(seq) - set('ACGU'):
        return [f'bad sequence (length {len(seq)} vs {len(target)}, or non-ACGU)']
    states = puzzle_states(puzzle)
    constraints = parse_constraints(puzzle['constraints'], len(states))
    # EternaJS tests the shape only where SHAPE is listed; a puzzle with no constraints at all
    # is still held to its target.
    shape = [v for name, v in constraints if name == 'SHAPE'] or ([] if constraints else [0])
    if not preds:
        return ['no prediction: the game cannot fold this sequence']
    bad = []
    for k in shape:
        if pair_table(preds[k]) != pair_table(states[k]['secstruct']):
            bad.append('SHAPE: MFE != target' if len(states) == 1 else
                       f'SHAPE: state {k + 1} prediction != target')
    if target_only:
        return bad
    mfe = preds[0]                                       # EternaJS counts pairs in state 1 only
    for i, (lock, b0, b) in enumerate(zip(puzzle['locks'], puzzle['begin_sequence'], seq)):
        if lock == 'x' and b != b0:
            bad.append(f'lock: position {i + 1} is {b}, must be {b0}')
    counts = pair_counts(seq, mfe)
    for name, v in constraints:
        if name == 'SHAPE':
            pass
        elif name in MAX_PAIRS:
            if counts[MAX_PAIRS[name]] > v:
                bad.append(f'{name}: {counts[MAX_PAIRS[name]]} > {v}')
        elif name in MIN_PAIRS:
            if counts[MIN_PAIRS[name]] < v:
                bad.append(f'{name}: {counts[MIN_PAIRS[name]]} < {v}')
        elif name.startswith('CONSECUTIVE_'):
            run = longest_run(seq, name[-1])
            if run >= v:
                bad.append(f'{name}: run of {run} >= {v}')
        elif name in MIN_F1:
            if preds.scores[name] < v:
                bad.append(f'{name}: {preds.scores[name]:.3f} < {v}')
        elif name in CLAMP_PROB:
            prob = preds.scores['CLAMP_PROB'][v[1]]
            if prob > v[0] if name == 'CLAMP_PROB_MAX' else prob < v[0]:
                bad.append(f'{name}: {prob:.3f} {">" if name == "CLAMP_PROB_MAX" else "<"} {v[0]}')
        elif name == 'PSEUDOKNOT':
            if not any(j >= 0 for j in crossed_pairs(pair_table(mfe))):
                bad.append('PSEUDOKNOT: no crossed pairs')
    return bad


def check(puzzles, designs, target_only=False, unique_mfe=False):
    """puzzles: {puzzle_id: row}; designs: list of dicts with puzzle_id, sequence.
    Returns designs with mfe, solved, reasons added (and n_mfe_tied with unique_mfe)."""
    for v in (1, 2) + tuple(OTHER_ENGINES):
        todo = [d for d in designs if engine(puzzles[d['puzzle_id']]['folder']) == v]
        seqs = [d['sequence'].strip() for d in todo]  # no case/T->U normalization: ACGU only
        ok = [i for i, s in enumerate(seqs) if s and not set(s) - set('ACGU')
              and len(s) == len(puzzles[todo[i]['puzzle_id']]['structure'])]
        items = [(seqs[i], puzzle_states(puzzles[todo[i]['puzzle_id']])) for i in ok]
        if not items:
            preds = {}
        elif v in (1, 2):
            preds = dict(zip(ok, predict_vienna(items, v)))
        else:
            preds = dict(zip(ok, OTHER_ENGINES[v](items, v)))
        for i, (d, seq) in enumerate(zip(todo, seqs)):
            pred = preds.get(i, [])
            mfe = ' | '.join(pred)
            reasons = failures(puzzles[d['puzzle_id']], seq, pred, target_only)
            if unique_mfe and (v not in (1, 2) or len(pred) != 1 or puzzle_states(puzzles[d['puzzle_id']])[0]['type'] != 'single'):
                sys.exit('--unique-mfe is only defined for single-state puzzles without a ligand')
            if unique_mfe:
                # Only worth asking once the design already folds to the target.
                n, cert = cooptimal_count(seq, v) if not reasons else ('', True)
                d['n_mfe_tied'] = n if cert else ''
                if not cert:
                    reasons.append('UNIQUE_MFE: undetermined, enumeration never reached the MFE')
                elif n and n > 1:
                    reasons.append(f'UNIQUE_MFE: {n} structures tie at the MFE')
            d.update(mfe=mfe, solved=int(not reasons), reasons='; '.join(reasons))
    return designs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('puzzles')
    ap.add_argument('designs')
    ap.add_argument('--target-only', action='store_true')
    ap.add_argument('--unique-mfe', action='store_true',
                    help='also require the target to be the only structure at the MFE')
    ap.add_argument('--out')
    a = ap.parse_args()
    puzzles = {r['puzzle_id']: r for r in csv.DictReader(open(a.puzzles))}
    designs = list(csv.DictReader(open(a.designs), delimiter='\t'))
    check(puzzles, designs, a.target_only, a.unique_mfe)
    out = open(a.out, 'w', newline='') if a.out else sys.stdout
    w = csv.DictWriter(out, list(designs[0].keys()), delimiter='\t')
    w.writeheader()
    w.writerows(designs)
    solved = {d['puzzle_id'] for d in designs if d['solved']}
    print(f'{sum(d["solved"] for d in designs)}/{len(designs)} designs pass; '
          f'{len(solved)}/{len({d["puzzle_id"] for d in designs})} puzzles solved', file=sys.stderr)


if __name__ == '__main__':
    main()
