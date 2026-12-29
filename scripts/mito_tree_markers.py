#!/usr/bin/env python3
"""Cohort mtDNA tree markers from a Himito assembly-by-variant matrix.

Two subcommands, run before and after IQ-TREE. Standard library only.

``alignment``  Himito ``call`` matrix (variants x assemblies) -> a
variable-site alignment for IQ-TREE plus the constant-site counts for
``-fconst``, and a dosage VCF of every variant for single-variant tests.

``markers``    IQ-TREE tree -> rooted, dated with rho, cut at one age.
Each clade crossing the cut is a haplotype marker. Writes the marker dosage
VCF and tables naming every marker's samples and defining variants.

Sites used for the tree
-----------------------
SNVs are used unless they fall in a masked region or site (homopolymer and
repeat tracts, PhyloTree's ignored hotspots, and by default the most
recurrent control-region sites), or too many assemblies are missing there.
Several alleles at one position share one alignment column.

An indel or SV is "confident" when it lies outside the masked regions, is
not a length change of a homopolymer (>= 3 bases) or of a tandem repeat
(>= 2 copies), and has enough carriers. With ``--indels confident`` each one
adds a column coded A (absent) / C (present). That treats a length change as
one substitution under the nucleotide model, which is an approximation; use
``--indels none`` to keep the tree on SNVs only. Either way every variant,
masked or not, is kept in the variant VCF and can still define a marker.

Constant sites
--------------
The alignment holds variable columns only, so IQ-TREE needs the number of
constant A, C, G, T sites (``-fconst``) or its branch lengths are inflated.
They are counted over reference positions that are neither masked nor
variable. ``<out>.stats.json`` records them with ``total_sites``, which
``markers`` uses to turn branch lengths (substitutions per site) into
substitutions.

Rooting and dating
------------------
Root, in order of preference: an ancestral tip added to the alignment
(``--rsrs`` here, ``--root-tip RSRS`` there), the branch that best separates
L0 from the rest (needs ``--haplogrep``), the midpoint. Node age is rho, the
mean distance from a node to the tips below it.

Branch lengths are substitutions counted on the tree: with ``--alignment``
(the FASTA ``alignment`` wrote) ``markers`` places every SNV column on the
rooted topology by Fitch parsimony and uses the number of changes on each
branch. IQ-TREE's own lengths are not used for dating, because under a
rate-heterogeneity model on thousands of near-identical genomes one
substitution comes out as several expected substitutions per site (3.9 in a
12.5k-assembly run). Without ``--alignment`` the ML lengths times
``total_sites`` are used as before, and a warning says so. Indel columns
shape the topology but are not counted. Years are substitutions per
site divided by ``--rate`` (1.665e-8, Soares et al. 2009, no
purifying-selection correction). Masking fast sites lowers the true rate of
what is left, so ages in years are somewhat underestimated; the cut itself
only depends on rho.

The cut walks down from the root and stops at the first node on each path
with rho at or below the cut, so markers never overlap and every assembly is
under exactly one.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
import sys
from collections import Counter, defaultdict, deque
from datetime import date

RATE_PER_SITE_YEAR = 1.665e-8
CHRM_LENGTH = 16569

# rCRS coordinates, 1-based, inclusive.
MASK_REGIONS = [
    (301, 316, "polyC_303_315"),
    (513, 525, "CA_repeat_514_524"),
    (565, 573, "polyC_568_573"),
    (955, 965, "polyC_956_965"),
    (3106, 3107, "rCRS_3107N"),
    (5895, 5899, "polyC_5895_5899"),
    (16180, 16194, "polyC_16184_16193"),
    (16519, 16519, "hotspot_16519"),
]
RECURRENT_SITES = [146, 150, 152, 195, 16093, 16129, 16311, 16362]

VARIANT_NAME = re.compile(r"^m\.(\d+)([ACGTN]+)>([ACGTN]+)$")
CELL = {"0": 0, "0.0": 0, "1": 1, "1.0": 1, "": 2}
MISSING = 2
MIN_CALIBRATION_CARRIERS = 5


def log(message):
    print(message, file=sys.stderr)


# --------------------------------------------------------------------------
# Shared readers
# --------------------------------------------------------------------------
def read_fasta(path):
    """First record of a FASTA: ``(id, sequence)``, sequence in upper case."""
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0] if line[1:].split() else ""
            elif name is not None:
                parts.append(line.strip())
    if name is None:
        raise SystemExit(f"{path} has no FASTA record")
    return name, "".join(parts).upper()


def read_matrix(path, drop_columns=()):
    """Himito matrix: ``(samples, variants, rows)``.

    ``rows[i]`` is a bytes of 0 (ref), 1 (alt) or 2 (missing), one per
    sample. Columns named in ``drop_columns`` (the reference, which Himito
    adds as a sequence of its own) are left out.
    """
    csv.field_size_limit(sys.maxsize)
    with open(path, newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        keep = [i for i, name in enumerate(header)
                if i > 0 and name not in drop_columns]
        samples = [header[i] for i in keep]
        if len(set(samples)) != len(samples):
            raise SystemExit(f"{path}: sample names are not unique")
        whole = len(keep) == len(header) - 1
        variants, rows = [], []
        for record in reader:
            cells = record[1:] if whole else [record[i] for i in keep]
            try:
                rows.append(bytes(map(CELL.__getitem__, cells)))
            except KeyError as error:
                raise SystemExit(
                    f"{path}: unexpected value {error} for {record[0]}")
            variants.append(record[0])
    return samples, variants, rows


def parse_variant(name):
    """``m.150C>T`` -> ``(150, 'C', 'T')``. Indels carry the anchor base."""
    match = VARIANT_NAME.match(name)
    if not match:
        raise SystemExit(f"cannot parse variant name {name!r}")
    return int(match.group(1)), match.group(2), match.group(3)


def read_haplogrep(path, min_quality):
    """``{sample: haplogroup}`` for rank-1 calls at or above ``min_quality``."""
    calls = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row.get("Rank") or 1) != 1:
                continue
            if float(row.get("Quality") or 0) < min_quality:
                continue
            calls.setdefault(row["SampleID"].strip(), row["Haplogroup"].strip())
    return calls


# --------------------------------------------------------------------------
# alignment
# --------------------------------------------------------------------------
def load_mask(extra_bed, keep_recurrent):
    """``{position: label}`` of masked reference positions."""
    regions = list(MASK_REGIONS)
    if not keep_recurrent:
        regions += [(p, p, f"recurrent_{p}") for p in RECURRENT_SITES]
    if extra_bed:
        with open(extra_bed) as handle:
            for line in handle:
                fields = line.split()
                if len(fields) < 3 or line.startswith(("#", "track", "browser")):
                    continue
                label = fields[3] if len(fields) > 3 else "user_mask"
                # BED is 0-based, half-open.
                regions.append((int(fields[1]) + 1, int(fields[2]), label))
    mask = {}
    for start, end, label in regions:
        for position in range(start, end + 1):
            mask.setdefault(position, label)
    return mask


def repeat_context(reference, position, ref, alt):
    """Why an indel is a length change of a repeat, or ``None``.

    The inserted or deleted sequence is reduced to its shortest repeat unit;
    the copies of that unit standing in the reference right after the anchor
    base are counted.
    """
    changed = alt[1:] if len(alt) > len(ref) else ref[1:]
    if not changed:
        return None
    unit = changed
    for size in range(1, len(changed) // 2 + 1):
        if len(changed) % size == 0 and changed == changed[:size] * (len(changed) // size):
            unit = changed[:size]
            break
    copies, cursor = 0, position
    while reference[cursor:cursor + len(unit)] == unit:
        copies += 1
        cursor += len(unit)
    if len(unit) == 1 and copies >= 3:
        return "homopolymer"
    if len(unit) > 1 and copies >= 2:
        return "tandem_repeat"
    return None


def classify_variants(variants, rows, reference, mask, kept, args):
    """Decide how each variant is used. Returns a list of dicts."""
    out = []
    n = len(kept)
    for name, row in zip(variants, rows):
        position, ref, alt = parse_variant(name)
        calls = bytes(row[i] for i in kept) if n != len(row) else row
        carriers = calls.count(1)
        missing = calls.count(MISSING)
        size = abs(len(ref) - len(alt))
        if len(ref) == 1 and len(alt) == 1:
            kind = "SNV"
        elif len(ref) == len(alt):
            kind = "MNV"
        elif size >= 50:
            kind = "SV"
        else:
            kind = "INS" if len(alt) > len(ref) else "DEL"

        span = range(position, position + len(ref))
        masked = next((mask[p] for p in span if p in mask), None)
        if masked:
            status = f"masked_{masked}"
        elif n and missing / n > args.max_site_missing:
            status = "high_missing"
        elif kind == "SNV":
            if reference[position - 1] != ref:
                status = "ref_mismatch"
            elif alt == "N" or ref == "N":
                status = "ambiguous_base"
            else:
                status = "tree_snv"
        elif kind == "MNV":
            status = "not_used_mnv"
        else:
            context = repeat_context(reference, position, ref, alt)
            if context:
                status = f"low_confidence_{context}"
            elif carriers < args.min_indel_carriers:
                status = "low_confidence_few_carriers"
            elif args.indels == "confident":
                status = "tree_indel"
            else:
                status = "confident_indel_not_in_tree"
        out.append({"name": name, "pos": position, "ref": ref, "alt": alt,
                    "kind": kind, "carriers": carriers, "missing": missing,
                    "status": status, "calls": calls})
    return out


def snv_columns(records, n):
    """One alignment column per SNV position. Returns ``(columns, constant)``.

    ``columns`` is a list of ``(position, bytes)``. ``constant`` counts the
    positions whose column turned out to hold a single base.
    """
    by_position = defaultdict(list)
    for record in records:
        if record["status"] == "tree_snv":
            by_position[record["pos"]].append(record)
    columns, constant = [], Counter()
    for position in sorted(by_position):
        group = by_position[position]
        column = bytearray(group[0]["ref"].encode() * n)
        for record in group:
            alt = ord(record["alt"])
            for i, call in enumerate(record["calls"]):
                if call == 1:
                    # Two alternative alleles in one assembly cannot both hold.
                    column[i] = alt if column[i] == ord(record["ref"]) else ord("N")
                elif call == MISSING and column[i] == ord(record["ref"]):
                    column[i] = ord("N")
        bases = set(column) - {ord("N")}
        if len(bases) > 1:
            columns.append((position, bytes(column)))
        else:
            for record in group:
                record["status"] = "monomorphic"
            if bases:
                constant[chr(bases.pop())] += 1
    return columns, constant


def write_variant_vcf(path, samples, records):
    """Every variant with its real position and alleles, FORMAT ``DS``."""
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.3\n")
        out.write(f"##fileDate={date.today():%Y%m%d}\n")
        out.write("##source=mito_tree_markers.py alignment\n")
        out.write(f"##contig=<ID=chrM,length={CHRM_LENGTH}>\n")
        out.write('##INFO=<ID=AC,Number=1,Type=Integer,Description="Carriers">\n')
        out.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Assemblies '
                  'with a call">\n')
        out.write('##INFO=<ID=VT,Number=1,Type=String,Description="SNV, MNV, '
                  'INS, DEL or SV">\n')
        out.write('##INFO=<ID=TREE,Number=1,Type=String,Description="How the '
                  'variant was used for the tree">\n')
        out.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="1 carrier, '
                  '0 non-carrier">\n')
        out.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL",
                             "FILTER", "INFO", "FORMAT", *samples]) + "\n")
        text = {0: "0", 1: "1", MISSING: "."}
        for record in sorted(records, key=lambda r: (r["pos"], r["ref"], r["alt"])):
            calls = record["full_calls"]
            carriers = calls.count(1)
            info = (f"AC={carriers};AN={len(calls) - calls.count(MISSING)};"
                    f"VT={record['kind']};TREE={record['status']}")
            out.write("\t".join([
                "chrM", str(record["pos"]), record["name"], record["ref"],
                record["alt"], ".", "PASS", info, "DS",
                *(text[c] for c in calls)]) + "\n")


def run_alignment(args):
    reference_id, reference = read_fasta(args.reference)
    drop = {reference_id, *args.drop_sample}
    samples, variants, rows = read_matrix(args.matrix, drop)
    log(f"matrix: {len(variants)} variants x {len(samples)} assemblies")
    if not samples or not variants:
        raise SystemExit("matrix is empty")

    # Assemblies missing too many sites would sit on long artefactual branches.
    n_variants = len(rows)
    missing_per_sample = [0] * len(samples)
    for row in rows:
        if MISSING in row:
            for i, call in enumerate(row):
                if call == MISSING:
                    missing_per_sample[i] += 1
    kept = [i for i, m in enumerate(missing_per_sample)
            if m / n_variants <= args.max_sample_missing]
    dropped = [i for i in range(len(samples)) if i not in set(kept)]
    log(f"assemblies: {len(kept)} kept, {len(dropped)} dropped for missing "
        f"more than {args.max_sample_missing:.0%} of variants")
    if len(kept) < 4:
        raise SystemExit("fewer than 4 assemblies left for a tree")

    mask = load_mask(args.mask_bed, args.keep_recurrent)
    records = classify_variants(variants, rows, reference, mask, kept, args)
    for record, row in zip(records, rows):
        record["full_calls"] = row
    n = len(kept)
    columns, constant = snv_columns(records, n)

    indel_columns = []
    for record in records:
        if record["status"] != "tree_indel":
            continue
        column = bytes({0: 65, 1: 67, MISSING: 78}[c] for c in record["calls"])
        if len(set(column) - {78}) > 1:
            indel_columns.append((record["name"], column))
        else:
            record["status"] = "monomorphic"

    variable = {position for position, _ in columns}
    excluded = {r["pos"] for r in records
                if r["kind"] == "SNV" and r["status"] in ("high_missing", "ref_mismatch", "ambiguous_base")}
    monomorphic = {r["pos"] for r in records
                   if r["kind"] == "SNV" and r["status"] == "monomorphic"}
    for position, base in enumerate(reference, start=1):
        if base not in "ACGT" or position in mask:
            continue
        if position in variable or position in excluded or position in monomorphic:
            continue
        constant[base] += 1
    fconst = [constant[b] for b in "ACGT"]

    tips = [samples[i] for i in kept]
    all_columns = [c for _, c in columns] + [c for _, c in indel_columns]
    if not all_columns:
        raise SystemExit("no variable site left for the tree")
    sequences = [bytes(t) for t in zip(*all_columns)]
    if args.rsrs:
        _, rsrs = read_fasta(args.rsrs)
        if len(rsrs) != len(reference):
            raise SystemExit(
                f"{args.rsrs} is {len(rsrs)} bases, the reference is "
                f"{len(reference)}; the root sequence must be in reference "
                "coordinates")
        if args.root_name in tips:
            raise SystemExit(f"an assembly is already named {args.root_name}")
        root = "".join(rsrs[p - 1] if rsrs[p - 1] in "ACGT" else "N"
                       for p, _ in columns) + "N" * len(indel_columns)
        tips.append(args.root_name)
        sequences.append(root.encode())

    with open(f"{args.out}.fasta", "w") as out:
        for tip, sequence in zip(tips, sequences):
            out.write(f">{tip}\n{sequence.decode()}\n")
    with open(f"{args.out}.fconst.txt", "w") as out:
        out.write(",".join(map(str, fconst)) + "\n")
    with open(f"{args.out}.columns.tsv", "w") as out:
        out.write("column\tkind\tposition_or_variant\n")
        for index, (position, _) in enumerate(columns, start=1):
            out.write(f"{index}\tSNV\t{position}\n")
        for index, (name, _) in enumerate(indel_columns, start=len(columns) + 1):
            out.write(f"{index}\tINDEL\t{name}\n")
    with open(f"{args.out}.sites.tsv", "w") as out:
        out.write("variant\tpos\tref\talt\ttype\tcarriers\tmissing\tstatus\n")
        for r in records:
            out.write(f"{r['name']}\t{r['pos']}\t{r['ref']}\t{r['alt']}\t"
                      f"{r['kind']}\t{r['carriers']}\t{r['missing']}\t{r['status']}\n")
    with open(f"{args.out}.dropped_samples.tsv", "w") as out:
        out.write("sample\tmissing_variants\n")
        for i in dropped:
            out.write(f"{samples[i]}\t{missing_per_sample[i]}\n")

    total_sites = len(columns) + sum(fconst)
    stats = {
        "assemblies": len(kept), "dropped_assemblies": len(dropped),
        "variants": len(records), "snv_columns": len(columns),
        "indel_columns": len(indel_columns),
        "constant_sites": dict(zip("ACGT", fconst)),
        "total_sites": total_sites,
        "root_tip": args.root_name if args.rsrs else None,
        "status": dict(Counter(r["status"] for r in records)),
    }
    with open(f"{args.out}.stats.json", "w") as out:
        json.dump(stats, out, indent=2)
        out.write("\n")
    if args.variant_vcf:
        write_variant_vcf(args.variant_vcf, samples, records)
    log(f"alignment: {len(columns)} SNV + {len(indel_columns)} indel columns, "
        f"{sum(fconst)} constant sites (-fconst {','.join(map(str, fconst))})")


# --------------------------------------------------------------------------
# Tree
# --------------------------------------------------------------------------
def parse_newick(text):
    """Newick -> ``(names, edges)``.

    Nodes are numbered from 0. ``names[i]`` is the tip name or ``None``.
    ``edges`` is a list of ``(node, node, length)``. Internal labels
    (support values) are ignored; a missing length is 0.
    """
    names, edges = [], []
    stack, current, last = [], None, None
    i, n = 0, len(text)

    def new_node(name=None):
        names.append(name)
        return len(names) - 1

    while i < n:
        char = text[i]
        if char == "(":
            node = new_node()
            if current is not None:
                stack.append(current)
            current, last = node, None
            i += 1
        elif char == ",":
            last = None
            i += 1
        elif char == ")":
            last = current
            current = stack.pop() if stack else None
            if current is not None:
                edges.append([current, last, 0.0])
            i += 1
        elif char == ";":
            break
        elif char == ":":
            j = i + 1
            while j < n and text[j] not in ",();":
                j += 1
            value = float(text[i + 1:j])
            for edge in reversed(edges):
                if edge[1] == last:
                    edge[2] = value
                    break
            i = j
        elif char.isspace():
            i += 1
        else:
            if char == "'":
                j = text.index("'", i + 1)
                label, j = text[i + 1:j], j + 1
            else:
                j = i
                while j < n and text[j] not in ":,();":
                    j += 1
                label = text[i:j].strip()
            if last is None:
                # A tip: attach it to the open clade.
                last = new_node(label)
                edges.append([current, last, 0.0])
            i = j
    return names, [tuple(e) for e in edges]


class RootedTree:
    """Tree oriented from a chosen root, with branch lengths in substitutions."""

    def __init__(self, names, edges, scale):
        self.names = list(names)
        self.adjacent = defaultdict(dict)
        for a, b, length in edges:
            self.adjacent[a][b] = length * scale
            self.adjacent[b][a] = length * scale
        self.parent, self.children, self.length = {}, defaultdict(list), {}
        self.order, self.root, self.rho = [], None, {}

    def tip(self, name):
        for node, label in enumerate(self.names):
            if label == name and len(self.adjacent[node]) == 1:
                return node
        return None

    def remove_tip(self, node):
        """Drop a tip; returns the node it was attached to."""
        (neighbour, _), = self.adjacent[node].items()
        del self.adjacent[neighbour][node]
        del self.adjacent[node]
        self.names[node] = None
        return neighbour

    def split_edge(self, a, b, from_a):
        """New node on the edge a-b, ``from_a`` away from a."""
        total = self.adjacent[a][b]
        from_a = min(max(from_a, 0.0), total)
        self.names.append(None)
        node = len(self.names) - 1
        del self.adjacent[a][b]
        del self.adjacent[b][a]
        self.adjacent[a][node] = self.adjacent[node][a] = from_a
        self.adjacent[b][node] = self.adjacent[node][b] = total - from_a
        return node

    def orient(self, root):
        self.root = root
        self.parent, self.length = {root: None}, {root: 0.0}
        self.children = defaultdict(list)
        self.order = [root]
        for node in self.order:
            for neighbour, length in self.adjacent[node].items():
                if neighbour != self.parent[node]:
                    self.parent[neighbour] = node
                    self.length[neighbour] = length
                    self.children[node].append(neighbour)
                    self.order.append(neighbour)

    def is_tip(self, node):
        return not self.children[node]

    def date(self):
        """rho: mean distance from each node to the tips below it."""
        total, weight = {}, {}
        for node in reversed(self.order):
            if self.is_tip(node):
                total[node], weight[node] = 0.0, 1
                continue
            total[node] = sum(total[c] + weight[c] * self.length[c]
                              for c in self.children[node])
            weight[node] = sum(weight[c] for c in self.children[node])
        self.rho = {node: total[node] / weight[node] for node in self.order}
        self.tips_below = weight

    def far(self, start):
        """Farthest tip from ``start``: ``(tip, distance, previous)``."""
        distance, previous = {start: 0.0}, {start: None}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbour, length in self.adjacent[node].items():
                if neighbour not in distance:
                    distance[neighbour] = distance[node] + length
                    previous[neighbour] = node
                    queue.append(neighbour)
        tips = [node for node in distance if len(self.adjacent[node]) == 1]
        tip = max(tips, key=distance.__getitem__)
        return tip, distance, previous

    def midpoint(self):
        """Node at the middle of the longest tip-to-tip path."""
        first, _, _ = self.far(next(iter(self.adjacent)))
        second, distance, previous = self.far(first)
        half, node = distance[second] / 2, second
        while previous[node] is not None and distance[previous[node]] > half:
            node = previous[node]
        if previous[node] is None:
            return node
        return self.split_edge(previous[node], node, half - distance[previous[node]])

    def split_on(self, inside):
        """Node on the edge that best separates the tips in ``inside``."""
        self.orient(next(iter(self.adjacent)))
        tips = [node for node in self.order if self.is_tip(node)]
        total_in = sum(1 for t in tips if self.names[t] in inside)
        total_out = len(tips) - total_in
        if not total_in or not total_out:
            return None
        below_in, below_out = Counter(), Counter()
        best, best_score = None, -1.0
        for node in reversed(self.order):
            if self.is_tip(node):
                if self.names[node] in inside:
                    below_in[node] = 1
                else:
                    below_out[node] = 1
            for child in self.children[node]:
                below_in[node] += below_in[child]
                below_out[node] += below_out[child]
            if node == self.root:
                continue
            score = abs(below_in[node] / total_in - below_out[node] / total_out)
            if score > best_score:
                best, best_score = node, score
        parent = self.parent[best]
        log(f"root: L0 branch separates the tree with score {best_score:.3f}")
        return self.split_edge(parent, best, self.adjacent[parent][best] / 2)

    def lineage(self, node):
        out = []
        while node is not None:
            out.append(node)
            node = self.parent[node]
        return out

    def mrca(self, nodes):
        depth = getattr(self, "_depth", None)
        if depth is None:
            depth = self._depth = {}
            for node in self.order:
                parent = self.parent[node]
                depth[node] = 0 if parent is None else depth[parent] + 1
        nodes = list(nodes)
        current = nodes[0]
        for other in nodes[1:]:
            while current != other:
                if depth[current] >= depth[other]:
                    current = self.parent[current]
                else:
                    other = self.parent[other]
        return current

    def newick(self, labels=None):
        """Rooted Newick, lengths in substitutions. ``labels`` names nodes."""
        labels = labels or {}
        text = {}
        for node in reversed(self.order):
            label = labels.get(node, self.names[node] or "")
            if self.is_tip(node):
                body = label
            else:
                body = "(" + ",".join(text.pop(c) for c in self.children[node]) + ")" + label
            text[node] = body if node == self.root else f"{body}:{self.length[node]:.6g}"
        return text[self.root] + ";"


def read_alignment(path):
    """Every record of an aligned FASTA: ``{name: bytes}``."""
    sequences, name, parts = {}, None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts).upper().encode()
                name, parts = line[1:].strip().split()[0], []
            elif name is not None:
                parts.append(line.strip())
    if name is not None:
        sequences[name] = "".join(parts).upper().encode()
    lengths = {len(s) for s in sequences.values()}
    if len(lengths) != 1:
        raise SystemExit(f"{path}: sequences are not all the same length")
    return sequences


# One hex digit per alignment column: a bit per base, all four for N or a gap.
_NIBBLE = bytes.maketrans(b"ACGT", b"1248")
_TO_NIBBLE = bytes(_NIBBLE[b] if chr(b) in "ACGT" else ord("f") for b in range(256))
_bit_count = getattr(int, "bit_count", None) or (lambda value: bin(value).count("1"))


def _occupied(value, ones):
    """A 1 in every column (hex digit) of ``value`` that is not 0."""
    return (value | value >> 1 | value >> 2 | value >> 3) & ones


def parsimony_lengths(tree, sequences, counted_columns, root_sequence=None):
    """Fitch parsimony on the rooted tree: substitutions on every branch.

    Sets ``tree.length`` to the number of changes in the first
    ``counted_columns`` alignment columns (the SNVs) on the branch above each
    node, and returns ``(counted, other)`` total changes. A column is one
    hex digit of a Python integer, so a node costs a few big-integer
    operations whatever the number of columns.

    When the tree gives no way to tell on which side of the root a change
    happened (no ``root_sequence``), it is shared equally between the
    branches under the root.
    """
    width = len(next(iter(sequences.values())))
    ones = int("1" * width, 16)
    counted = int("f" * counted_columns + "0" * (width - counted_columns), 16) \
        if counted_columns else 0

    sets = {}
    for node in reversed(tree.order):
        if tree.is_tip(node):
            name = tree.names[node]
            if name not in sequences:
                raise SystemExit(f"tip {name!r} is not in the alignment")
            sets[node] = int(sequences[name].translate(_TO_NIBBLE), 16)
            continue
        current = None
        for child in tree.children[node]:
            if current is None:
                current = sets[child]
                continue
            both = current & sets[child]
            agree = _occupied(both, ones) * 15
            current = both | ((current | sets[child]) & ~agree)
        sets[node] = current

    def lowest(value):
        """The lowest base of every column's set."""
        b0 = value & ones
        b1 = (value >> 1) & ones & ~b0
        b2 = (value >> 2) & ones & ~b0 & ~b1
        b3 = (value >> 3) & ones & ~b0 & ~b1 & ~b2
        return b0 | b1 << 1 | b2 << 2 | b3 << 3

    root = tree.root
    hint = 0
    if root_sequence is not None:
        hint = int(root_sequence.translate(_TO_NIBBLE), 16)
        # An N in the ancestral sequence says nothing.
        hint &= ~(_occupied(hint ^ lowest(hint), ones) * 15)
    hinted = sets[root] & hint
    rest = sets[root] & ~(_occupied(hinted, ones) * 15)
    # Columns where the root holds several bases and nothing settles which.
    undecided_columns = _occupied(rest ^ lowest(rest), ones)
    undecided = undecided_columns * 15
    state = {root: hinted | lowest(rest)}

    totals = [0, 0]
    tree.length[root] = 0.0
    for node in tree.order:
        if node == root:
            continue
        parent = tree.parent[node]
        kept = state[parent] & sets[node]
        if parent == root and undecided:
            # Under an undecided root column each branch takes its own base,
            # one of the root's when it has any of them.
            kept = (kept & ~undecided) | lowest(sets[root] & sets[node] & undecided)
        state[node] = kept | lowest(sets[node] & ~(_occupied(kept, ones) * 15))
        changed = _occupied(state[node] & ~state[parent], ones)
        if parent == root:
            changed &= ~undecided_columns
        on_counted = _bit_count(changed & counted)
        tree.length[node] = float(on_counted)
        totals[0] += on_counted
        totals[1] += _bit_count(changed) - on_counted

    shared = 0
    if undecided:
        # One change for every base beyond the first seen under the root.
        seen = 0
        for child in tree.children[root]:
            seen |= state[child] & undecided
        shared = _bit_count(seen & counted) - _bit_count(undecided_columns & counted)
        other = (_bit_count(seen) - _bit_count(undecided_columns)) - shared
        for child in tree.children[root]:
            tree.length[child] += shared / len(tree.children[root])
        totals[0] += shared
        totals[1] += other
    return totals[0], totals[1], shared


def cut_by_age(tree, cut_rho):
    """``{node: marker node}``; ``None`` for a node above the cut."""
    marker = {}
    for node in tree.order:
        parent = tree.parent[node]
        if parent is not None and marker[parent] is not None:
            marker[node] = marker[parent]
        elif tree.rho[node] <= cut_rho:
            marker[node] = node
        else:
            marker[node] = None
    return marker


def name_prefix(haplogroup, length):
    """N-character haplogroup prefix that never cuts a number in two.

    ``+variant`` suffixes and joint names (``L3e'i'k'x``) give ``None``, as
    does a name shorter than ``length``.
    """
    base = haplogroup.split("+")[0].strip()
    if "'" in base or len(base) < length or not re.match(r"^[A-Z]+[0-9a-z]*$", base):
        return None
    if len(base) > length and base[length - 1].isdigit() and base[length].isdigit():
        return None
    return base[:length]


def calibrate_cut(tree, tip_of, haplogroups, length):
    """Median rho of the N-character haplogroups, weighted by carriers.

    A haplogroup's age is the rho of the common ancestor of its assemblies.
    Haplogroups with fewer than ``MIN_CALIBRATION_CARRIERS`` are left out.
    """
    groups = defaultdict(list)
    for sample, haplogroup in haplogroups.items():
        prefix = name_prefix(haplogroup, length)
        if prefix and sample in tip_of:
            groups[prefix].append(tip_of[sample])
    table, values = [], []
    for prefix, tips in groups.items():
        # The common ancestor of a few assemblies says little about the clade.
        if len(tips) < MIN_CALIBRATION_CARRIERS:
            continue
        rho = tree.rho[tree.mrca(tips)]
        table.append((prefix, rho, len(tips)))
        values.extend([rho] * len(tips))
    if not values:
        return None, table
    table.sort(key=lambda row: (-row[2], row[0]))
    return statistics.median(values), table


def vcf_id(name):
    return re.sub(r"[\s;,=]+", "_", name)


def run_markers(args):
    with open(args.stats) as handle:
        stats = json.load(handle)
    total_sites = stats["total_sites"]
    with open(args.tree) as handle:
        names, edges = parse_newick(handle.read())
    tree = RootedTree(names, edges, total_sites)
    log(f"tree: {sum(1 for n in tree.adjacent if len(tree.adjacent[n]) == 1)} tips, "
        f"{total_sites} sites")

    haplogroups = read_haplogrep(args.haplogrep, args.min_quality) if args.haplogrep else {}
    root_tip = args.root_tip or stats.get("root_tip")
    root = None
    if root_tip:
        tip = tree.tip(root_tip)
        if tip is None:
            raise SystemExit(f"root tip {root_tip!r} is not in the tree")
        root = tree.remove_tip(tip)
        log(f"root: ancestral tip {root_tip}")
    elif haplogroups:
        inside = {s for s, h in haplogroups.items() if h.startswith("L0")}
        root = tree.split_on(inside)
    if root is None:
        root = tree.midpoint()
        log("root: midpoint (no ancestral tip, no L0 calls)")
    tree.orient(root)

    if args.alignment:
        sequences = read_alignment(args.alignment)
        width = len(next(iter(sequences.values())))
        snv_columns = stats.get("snv_columns", width)
        if snv_columns + stats.get("indel_columns", 0) != width:
            raise SystemExit(
                f"{args.alignment} has {width} columns, {args.stats} says "
                f"{snv_columns} SNV + {stats.get('indel_columns', 0)} indel")
        ml_total = sum(tree.length.values())
        counted, other, shared = parsimony_lengths(
            tree, sequences, snv_columns, sequences.get(root_tip) if root_tip else None)
        log(f"branch lengths: {counted:.0f} SNV changes by parsimony on "
            f"{snv_columns} columns ({other:.0f} indel changes not counted; "
            f"{shared} at the root shared between its branches)")
        if counted:
            log(f"branch lengths: the ML lengths gave {ml_total:.0f}, "
                f"{ml_total / counted:.2f} per counted substitution")
    else:
        log("WARNING: no --alignment, so branch lengths are IQ-TREE's lengths "
            "times the number of sites; under +G on a large tree these "
            "overstate substitutions several-fold, and so do rho and the ages")
    tree.date()

    years_per_substitution = 1.0 / (args.rate * total_sites)
    log(f"root age: rho {tree.rho[root]:.1f}, "
        f"{tree.rho[root] * years_per_substitution / 1000:.0f} ky")

    tip_of = {tree.names[n]: n for n in tree.order if tree.is_tip(n)}
    calibration = []
    if args.cut_rho is not None:
        cut_rho = args.cut_rho
    elif args.cut_years is not None:
        cut_rho = args.cut_years / years_per_substitution
    else:
        cut_rho, calibration = (calibrate_cut(tree, tip_of, haplogroups, args.prefix_length)
                                if haplogroups else (None, []))
        if cut_rho is None:
            cut_rho = args.default_cut_years / years_per_substitution
            log(f"cut: no haplogroup to calibrate on, using "
                f"{args.default_cut_years:.0f} years")
    log(f"cut: rho {cut_rho:.2f}, {cut_rho * years_per_substitution:.0f} years")

    marker_of = cut_by_age(tree, cut_rho)
    members = defaultdict(list)
    for sample, tip in tip_of.items():
        members[marker_of[tip]].append(sample)
    # A tip always has rho 0, so every tip is under a marker.
    rank = {node: i for i, node in enumerate(tree.order)}
    kept = sorted((m for m, who in members.items() if len(who) >= args.min_carriers),
                  key=rank.__getitem__)
    if not kept:
        largest = max(len(who) for who in members.values())
        raise SystemExit(
            f"no clade under the cut ({cut_rho * years_per_substitution:.0f} years) "
            f"has >= {args.min_carriers} carriers; the largest has {largest}. "
            "Lower --min-carriers or use an older cut.")
    width =max(4, len(str(len(kept))))
    marker_id = {m: f"mtclade_{i:0{width}d}" for i, m in enumerate(kept, start=1)}

    reference_id = read_fasta(args.reference)[0] if args.reference else None
    samples, variants, rows = read_matrix(
        args.matrix, {reference_id, root_tip} - {None})
    index = {sample: i for i, sample in enumerate(samples)}
    sample_marker = {}
    for marker, who in members.items():
        for sample in who:
            sample_marker[sample] = marker
    unknown = [s for s in sample_marker if s not in index]
    if unknown:
        raise SystemExit(
            f"{len(unknown)} tips are not matrix samples, e.g. {unknown[0]!r}; "
            "IQ-TREE renames tips that hold unusual characters")

    # Variants that mark a clade: carried by nearly all of it, rare outside.
    marker_index = [sample_marker.get(s) for s in samples]
    defining = defaultdict(list)
    for name, row in zip(variants, rows):
        carried = Counter()
        total = 0
        for i, call in enumerate(row):
            if call == 1 and marker_index[i] is not None:
                carried[marker_index[i]] += 1
                total += 1
        for marker, count in carried.items():
            if marker in marker_id and count / len(members[marker]) >= args.defining_fraction \
                    and count / total >= args.defining_fraction:
                defining[marker].append(name)

    with open(f"{args.out}.markers.tsv", "w") as out:
        out.write("marker\trho\tage_years\tcarriers\thaplogroup\t"
                  "haplogroup_fraction\tn_defining\tdefining_variants\n")
        for marker in kept:
            labels = Counter(haplogroups[s] for s in members[marker] if s in haplogroups)
            top, count = labels.most_common(1)[0] if labels else (".", 0)
            fraction = f"{count / sum(labels.values()):.3f}" if labels else "."
            out.write("\t".join([
                marker_id[marker], f"{tree.rho[marker]:.3f}",
                f"{tree.rho[marker] * years_per_substitution:.0f}",
                str(len(members[marker])), top, fraction,
                str(len(defining[marker])),
                ",".join(defining[marker]) or "."]) + "\n")

    with open(f"{args.out}.samples.tsv", "w") as out:
        # Substitutions private to the assembly, and from the root down to it:
        # an assembly far above the others on either is worth a look.
        depth = {tree.root: 0.0}
        for node in tree.order[1:]:
            depth[node] = depth[tree.parent[node]] + tree.length[node]
        out.write("sample\tmarker\thaplogroup\tin_tree\t"
                  "terminal_substitutions\troot_to_tip_substitutions\n")
        for sample in samples:
            marker = sample_marker.get(sample)
            tip = tip_of.get(sample)
            out.write("\t".join([
                sample, marker_id.get(marker, "."),
                haplogroups.get(sample, "."),
                "yes" if sample in sample_marker else "no",
                "." if tip is None else f"{tree.length[tip]:g}",
                "." if tip is None else f"{depth[tip]:g}"]) + "\n")

    with open(f"{args.out}.calibration.tsv", "w") as out:
        out.write(f"prefix{args.prefix_length}\trho\tage_years\tcarriers\n")
        for prefix, rho, carriers in calibration:
            out.write(f"{prefix}\t{rho:.3f}\t{rho * years_per_substitution:.0f}"
                      f"\t{carriers}\n")

    with open(f"{args.out}.rooted.nwk", "w") as out:
        out.write(tree.newick(marker_id) + "\n")

    with open(f"{args.out}.dosage.vcf", "w") as out:
        out.write("##fileformat=VCFv4.3\n")
        out.write(f"##fileDate={date.today():%Y%m%d}\n")
        out.write("##source=mito_tree_markers.py markers\n")
        out.write(f"##contig=<ID=chrM,length={max(CHRM_LENGTH, len(kept))}>\n")
        out.write(f"##ageCut=<rho={cut_rho:.3f},"
                  f"years={cut_rho * years_per_substitution:.0f}>\n")
        out.write("##branchLengths="
                  f"{'parsimony' if args.alignment else 'ML_times_sites'}\n")
        out.write('##INFO=<ID=HI,Number=1,Type=String,Description="Tree clade; '
                  'POS is an arbitrary index, REF/ALT are placeholders">\n')
        out.write('##INFO=<ID=HG,Number=1,Type=String,Description="Most common '
                  'Haplogrep haplogroup in the clade">\n')
        out.write('##INFO=<ID=RHO,Number=1,Type=Float,Description="Clade age in '
                  'substitutions (rho)">\n')
        out.write('##INFO=<ID=AGE,Number=1,Type=Integer,Description="Clade age '
                  'in years">\n')
        out.write('##INFO=<ID=AC,Number=1,Type=Integer,Description="Carriers">\n')
        out.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Assemblies '
                  'in the tree">\n')
        out.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Clade '
                  f'dosage: {args.carrier_dosage} carrier, 0 non-carrier">\n')
        out.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL",
                             "FILTER", "INFO", "FORMAT", *samples]) + "\n")
        in_tree = sum(1 for s in samples if s in sample_marker)
        carrier = str(args.carrier_dosage)
        for position, marker in enumerate(kept, start=1):
            labels = Counter(haplogroups[s] for s in members[marker] if s in haplogroups)
            top = vcf_id(labels.most_common(1)[0][0]) if labels else "."
            info = (f"HI={marker_id[marker]};HG={top};RHO={tree.rho[marker]:.3f};"
                    f"AGE={tree.rho[marker] * years_per_substitution:.0f};"
                    f"AC={len(members[marker])};AN={in_tree}")
            values = ["." if s not in sample_marker
                      else carrier if sample_marker[s] == marker else "0"
                      for s in samples]
            out.write("\t".join(["chrM", str(position), marker_id[marker], "A",
                                 "G", ".", "PASS", info, "DS", *values]) + "\n")

    small = sum(len(who) for m, who in members.items() if m not in marker_id)
    log(f"markers: {len(kept)} clades with >= {args.min_carriers} carriers; "
        f"{small} assemblies are in smaller clades and carry no marker")


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    a = commands.add_parser("alignment", help="matrix -> IQ-TREE alignment",
                            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    a.add_argument("--matrix", required=True, help="Himito call matrix.csv")
    a.add_argument("--reference", required=True, help="rCRS FASTA used by Himito")
    a.add_argument("--out", required=True, help="output prefix")
    a.add_argument("--rsrs", help="ancestral sequence in reference coordinates, "
                                  "added as a tip to root the tree")
    a.add_argument("--root-name", default="RSRS", help="name of that tip")
    a.add_argument("--drop-sample", action="append", default=[],
                   help="matrix column to leave out (repeatable)")
    a.add_argument("--mask-bed", help="extra regions to mask (BED, rCRS)")
    a.add_argument("--keep-recurrent", action="store_true",
                   help="keep the recurrent control-region SNV sites")
    a.add_argument("--max-site-missing", type=float, default=0.05)
    a.add_argument("--max-sample-missing", type=float, default=0.05)
    a.add_argument("--indels", choices=("confident", "none"), default="confident",
                   help="add confident indels and SVs to the alignment")
    a.add_argument("--min-indel-carriers", type=int, default=2)
    a.add_argument("--variant-vcf", help="write a dosage VCF of every variant")
    a.set_defaults(run=run_alignment)

    m = commands.add_parser("markers", help="tree -> clade markers",
                            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    m.add_argument("--tree", required=True, help="IQ-TREE .treefile")
    m.add_argument("--stats", required=True, help="<out>.stats.json of alignment")
    m.add_argument("--matrix", required=True, help="Himito call matrix.csv")
    m.add_argument("--alignment", help="<out>.fasta of alignment; branch lengths "
                                       "become substitutions counted on the tree")
    m.add_argument("--reference", help="rCRS FASTA; its id is dropped from the matrix")
    m.add_argument("--out", required=True, help="output prefix")
    m.add_argument("--root-tip", help="ancestral tip to root on "
                                      "(default: the one alignment added)")
    m.add_argument("--haplogrep", help="Haplogrep 3 table: labels, calibration "
                                       "and the L0 root when there is no root tip")
    m.add_argument("--min-quality", type=float, default=0.8,
                   help="Haplogrep quality needed to use a label")
    m.add_argument("--cut-years", type=float, default=None)
    m.add_argument("--cut-rho", type=float, default=None,
                   help="cut in substitutions; overrides --cut-years")
    m.add_argument("--prefix-length", type=int, default=5,
                   help="without a cut, match the age of haplogroup names of "
                        "this length (needs --haplogrep)")
    m.add_argument("--default-cut-years", type=float, default=10000,
                   help="cut used when nothing else sets it")
    m.add_argument("--rate", type=float, default=RATE_PER_SITE_YEAR,
                   help="substitutions per site per year")
    m.add_argument("--min-carriers", type=int, default=1)
    m.add_argument("--defining-fraction", type=float, default=0.9,
                   help="a defining variant is carried by this share of the "
                        "clade, and this share of its carriers are in the clade")
    m.add_argument("--carrier-dosage", type=int, choices=(1, 2), default=1)
    m.set_defaults(run=run_markers)

    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
