from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import permutations, product
import bisect
import gzip
import re


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


class Reference:
    def __init__(self, path):
        self.path = path
        self.entries = {}
        self.sequences = {}
        self.handle = None
        try:
            with open(str(path) + ".fai") as index:
                for line in index:
                    chrom, length, offset, bases, width, *_ = line.split()
                    self.entries[chrom] = tuple(map(int, (length, offset, bases, width)))
        except FileNotFoundError:
            if path.stat().st_size > 50_000_000:
                raise ValueError("a FASTA index (.fai) is required for references above 50 MB")
            chrom = None
            with open_text(path) as fasta:
                for line in fasta:
                    if line.startswith(">"):
                        chrom = line[1:].split()[0]
                        if chrom in self.sequences:
                            raise ValueError(f"duplicate FASTA contig {chrom}")
                        self.sequences[chrom] = bytearray()
                    elif chrom is not None:
                        self.sequences[chrom].extend(line.strip().upper().encode("ascii"))
        else:
            self.handle = path.open("rb")
        if not (self.entries or self.sequences):
            raise ValueError("empty FASTA")
        self.contig_lengths = ({c: row[0] for c, row in self.entries.items()} if self.handle
                               else {c: len(seq) for c, seq in self.sequences.items()})
        if self.handle and self.handle.read(2) == b"\x1f\x8b":
            self.close()
            raise ValueError("use an uncompressed indexed FASTA")

    def close(self):
        if self.handle:
            self.handle.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def fetch(self, chrom, start, end):
        if self.handle:
            if chrom not in self.entries:
                raise ValueError(f"contig {chrom!r} is absent from the reference index")
            length, offset, bases, width = self.entries[chrom]
        else:
            if chrom not in self.sequences:
                raise ValueError(f"contig {chrom!r} is absent from FASTA")
            sequence = self.sequences[chrom]
            length = len(sequence)
        if not 0 <= start <= end <= length:
            raise ValueError(f"interval outside FASTA: {chrom}:{start}-{end}")
        if not self.handle:
            return sequence[start:end].decode("ascii")
        if start == end:
            return ""
        first = offset + (start // bases) * width + start % bases
        last = offset + ((end - 1) // bases) * width + (end - 1) % bases + 1
        self.handle.seek(first)
        seq = b"".join(self.handle.read(last - first).splitlines()).decode("ascii").upper()
        if len(seq) != end - start:
            raise ValueError(f"FASTA and index disagree at {chrom}:{start}-{end}")
        return seq

    def lengths(self):
        return self.contig_lengths


class Regions:
    def __init__(self, path, lengths):
        data = defaultdict(list)
        with open_text(path) as bed:
            for number, line in enumerate(bed, 1):
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                chrom, start, end, *_ = line.split()
                start, end = int(start), int(end)
                if not 0 <= start < end <= lengths.get(chrom, 0):
                    raise ValueError(f"{path}:{number}: BED interval outside reference")
                data[chrom].append((start, end))
        self.spans = {}
        for chrom, ranges in data.items():
            merged = []
            for start, end in sorted(ranges):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
                else:
                    merged.append((start, end))
            self.spans[chrom] = tuple(zip(*merged))
        if not self.spans:
            raise ValueError(f"{path}: empty BED")

    def contains(self, chrom, start, end):
        starts, ends = self.spans.get(chrom, ((), ()))
        at = bisect.bisect_right(starts, start) - 1
        return at >= 0 and end <= ends[at]

    def size(self):
        return sum(e - s for starts, ends in self.spans.values() for s, e in zip(starts, ends))


@dataclass(frozen=True)
class Edit:
    start: int
    end: int
    alt: str

    def kind(self):
        length = self.end - self.start
        if length == len(self.alt):
            return "SNP" if length == 1 else "MNP"
        return "INDEL"


@dataclass
class Site:
    start: int
    end: int
    genotype: tuple
    phase: str | None
    gq: float | None
    edits: tuple
    normalized: tuple


def minimal(start, ref, alt):
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        start, ref, alt = start + 1, ref[1:], alt[1:]
    return Edit(start, start + len(ref), alt)


def left_align(ref, chrom, edit, max_shift):
    if bool(edit.end - edit.start) == bool(edit.alt):
        return edit, False
    start = edit.start
    end = edit.end
    bases = edit.alt or ref.fetch(chrom, start, end)
    upstream = ref.fetch(chrom, max(0, start - max_shift - 1), start)
    for i, base in enumerate(reversed(upstream)):
        if base != bases[-1]:
            break
        if i == max_shift:
            return Edit(start, end, bases if edit.alt else ""), True
        start -= 1
        end -= 1
        bases = base + bases[:-1]
    return Edit(start, end, bases if edit.alt else ""), False


def load_vcf(path, ref, confident, sample, max_shift, expected_ploidy=None, min_qual=None):
    sites = defaultdict(list)
    counts = Counter()
    lengths = ref.lengths()
    with open_text(path) as text:
        selected = None
        for n, line in enumerate(text, 1):
            if not line.strip():
                continue
            if line.startswith("#"):
                if line.startswith("#CHROM\t"):
                    samples = line.rstrip().split("\t")[9:]
                    if sample is None and len(samples) == 1:
                        selected = 0
                    elif sample is not None and sample in samples:
                        selected = samples.index(sample)
                    else:
                        raise ValueError(f"{path}: select a genotype sample from {samples}")
                continue
            if selected is None:
                raise ValueError(f"{path}: VCF requires a sample header")
            cols = line.rstrip().split("\t")
            if len(cols) <= 9 + selected:
                raise ValueError(f"{path}:{n}: incomplete VCF genotype record")
            chrom, pos, _, bases, alt, qual, filt = cols[:7]
            start, bases = int(pos) - 1, bases.upper()
            end = start + len(bases)
            if chrom not in lengths:
                raise ValueError(f"{path}:{n}: unknown reference contig {chrom}")
            if not confident.contains(chrom, start, end):
                counts["outside_mask"] += 1
                continue
            if filt not in (".", "PASS") or (min_qual is not None and
                                                (qual == "." or float(qual) < min_qual)):
                counts["filtered"] += 1
                continue
            fmt = dict(zip(cols[8].split(":"), cols[9 + selected].split(":")))
            gt = fmt.get("GT", ".")
            alleles = re.split(r"[/|]", gt)
            if all(a == "0" for a in alleles):
                continue
            if "." in alleles:
                counts["missing_genotype"] += 1
                continue
            genotype = tuple(map(int, alleles))
            if len(genotype) not in (1, 2) or (expected_ploidy and len(genotype) != expected_ploidy):
                counts["ploidy_disagreement"] += 1
                if len(genotype) not in (1, 2):
                    counts["unsupported_ploidy"] += 1
                    continue
            if ref.fetch(chrom, start, end) != bases:
                raise ValueError(f"{path}:{n}: REF disagrees with FASTA at {chrom}:{pos}")
            phase = fmt.get("PS", "implicit") if "|" in gt and "/" not in gt else None
            if phase == ".":
                phase = "implicit"
            gq = float(fmt["GQ"]) if fmt.get("GQ", ".") != "." else None
            alts = alt.upper().split(",")
            edits, normalized = {}, {}
            for a in sorted(set(genotype) - {0}):
                if not 0 < a <= len(alts):
                    raise ValueError(f"{path}:{n}: genotype allele {a} is absent")
                allele = alts[a - 1]
                if not re.fullmatch(r"[ACGT]+", allele) or not re.fullmatch(r"[ACGT]+", bases):
                    counts["unsupported_allele"] += 1
                    continue
                edit = minimal(start, bases, allele)
                if edit.start == edit.end and not edit.alt:
                    raise ValueError(f"{path}:{n}: REF and ALT are identical")
                norm, limited = left_align(ref, chrom, edit, max_shift)
                if limited:
                    counts["normalization_limited"] += 1
                elif not confident.contains(chrom, min(start, norm.start), max(end, norm.end)):
                    counts["normalization_crosses_mask"] += 1
                else:
                    edits[a] = edit
                    normalized[a] = norm
            if edits:
                if len(normalized.values()) != len(set(normalized.values())):
                    raise ValueError(f"{path}:{n}: duplicate normalized ALT alleles")
                if len(edits) != len(set(genotype) - {0}):
                    counts["partly_unsupported_record"] += 1
                    continue
                sites[chrom].append(Site(min(start, *(e.start for e in normalized.values())), end,
                                        genotype, phase, gq, tuple(edits.items()),
                                        tuple(normalized.items())))
        if selected is None:
            raise ValueError(f"{path}: missing VCF sample header")
    return sites, counts


def clusters(truth, query, padding):
    labelled = [(0, s) for s in truth] + [(1, s) for s in query]
    inputs = ([], [])
    start = end = 0
    for side, site in sorted(labelled, key=lambda pair: pair[1].start):
        if site.start > end + padding and any(inputs):
            yield start, end, inputs
            inputs = ([], [])
        if not any(inputs):
            start, end = site.start, site.end
        inputs[side].append(site)
        end = max(site.end, end)
    if any(inputs):
        yield start, end, inputs


def compose(reference, start, edits):
    parts = []
    cursor = start
    last_start = -1
    for edit in sorted(set(edits), key=lambda e: (e.start, e.end, e.alt)):
        if edit.start < cursor or edit.start == edit.end == last_start:
            return None
        parts.extend((reference[cursor - start:edit.start - start], edit.alt))
        cursor, last_start = edit.end, edit.start
    parts.append(reference[cursor - start:])
    return "".join(parts)


def signatures(reference, start, sites, ploidy, phase_budget):
    phases = {}
    groups = []
    for site in sites:
        if len(site.genotype) != ploidy:
            return set()
        genotype = site.genotype
        if len(set(genotype)) == 1:
            groups.append([(site, genotype)])
        elif site.phase is not None:
            phases.setdefault(site.phase, []).append((site, genotype))
        else:
            groups.append([(site, genotype)])
    groups.extend(phases.values())
    options = []
    total = 1
    for group in groups:
        if all(len(set(gt)) == 1 for _, gt in group):
            options.append([group])
        else:
            options.append([[(s, tuple(gt[i] for i in order)) for s, gt in group]
                            for order in permutations(range(ploidy))])
        total *= len(options[-1])
        if total > phase_budget:
            raise OverflowError("phase budget")
    out = set()
    for assignment in product(*options):
        hap = [[] for _ in range(ploidy)]
        for group in assignment:
            for site, ordered_gt in group:
                edits = dict(site.edits)
                for h, a in enumerate(ordered_gt):
                    if a in edits:
                        hap[h].append(edits[a])
        seqs = [compose(reference, start, h) for h in hap]
        if all(s is not None for s in seqs):
            out.add(tuple(sorted(seqs)))
    return out


def partial_signatures(reference, start, sites, phase_budget):
    results = defaultdict(dict)
    if not sites or len({len(s.genotype) for s in sites}) != 1:
        return results
    ploidy = len(sites[0].genotype)
    for mask in range(1, 1 << len(sites)):
        selected = [s for i, s in enumerate(sites) if mask & (1 << i)]
        for genotype in signatures(reference, start, selected, ploidy, phase_budget):
            key = frozenset(seq for seq in genotype if seq != reference)
            if key:
                results[key].setdefault(mask, set()).add(genotype)
    return results


def compare_cluster(reference, start, truth, query, budget):
    for sites in (truth, query):
        edits = [e for s in sites for _, e in s.normalized]
        if len(set(edits)) != len(edits):
            raise OverflowError("duplicate normalized allele")
    if not truth or not query:
        return [{}, {}]
    matches = [{}, {}]
    left = partial_signatures(reference, start, truth, budget)
    right = partial_signatures(reference, start, query, budget)
    weights = [[len(s.edits) for s in sites] for sites in (truth, query)]
    scores = [{mask: sum(v for i, v in enumerate(w) if mask & (1 << i))
               for mask in range(1, 1 << len(w))} for w in weights]
    winner = None
    best_score = (0, False)
    ambiguous = False
    for key in left.keys() & right.keys():
        for t, tg in left[key].items():
            for q, qg in right[key].items():
                exact = not tg.isdisjoint(qg)
                score = (scores[0][t] + scores[1][q], exact)
                if score > best_score:
                    winner, best_score, ambiguous = (t, q), score, False
                elif score == best_score and winner != (t, q):
                    ambiguous = True
    if ambiguous:
        raise OverflowError("equally supported subset matches")
    seen = [set(), set()]
    if winner:
        for i, (mask, sites) in enumerate(zip(winner, (truth, query))):
            for row, site in enumerate(sites):
                if mask & (1 << row):
                    seen[i].add(row)
                    matches[i].update({(row, a): best_score[1] for a, _ in site.edits})
    keys = [defaultdict(list), defaultdict(list)]
    for side, sites in enumerate((truth, query)):
        for row, site in enumerate(sites):
            if row not in seen[side]:
                for a, edit in site.normalized:
                    keys[side][edit].append((row, a, site.genotype.count(a), len(site.genotype)))
    for edit in keys[0].keys() & keys[1].keys():
        t, q = keys[0][edit][0], keys[1][edit][0]
        matches[0][t[:2]] = matches[1][q[:2]] = t[2:] == q[2:]
    return matches
