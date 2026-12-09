import os
import re
import csv
import json
import copy
import argparse
from io import StringIO
from collections import Counter
from Bio import Phylo, SeqIO


parser = argparse.ArgumentParser(
    description="Identifies molecular and structural synapomorphies and maps them onto the rooted phylogenetic tree"
)
parser.add_argument(
    "--tree",
    type=str,
    default="results/08_phylogeny/IQtree/IQtree.treefile",
    help="Path to the IQ-TREE Newick treefile (default: results/08_phylogeny/IQtree/IQtree.treefile)",
)
parser.add_argument(
    "--alignment",
    type=str,
    default="results/08_phylogeny/unified_fasta/unified.fasta",
    help="Path to concatenated aligned FASTA (default: results/08_phylogeny/unified_fasta/unified.fasta)",
)
parser.add_argument(
    "--partitions",
    type=str,
    default="results/08_phylogeny/unified_fasta/partitions.nex",
    help="Path to NEXUS partitions file (default: results/08_phylogeny/unified_fasta/partitions.nex)",
)
parser.add_argument(
    "--gb_dir",
    type=str,
    default="results/07_dloop",
    help="Directory with annotated GenBank (.gb) files for all species (default: results/07_dloop)",
)
parser.add_argument(
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Path to sampling manifest CSV (default: manifest/sampling.csv)",
)
parser.add_argument(
    "-o",
    "--out",
    type=str,
    default="results/10_synapomorphies",
    help="Output directory for synapomorphy tables, annotated tree, and JSON (default: results/10_synapomorphies)",
)
parser.add_argument(
    "--cr2_remnant_threshold",
    type=int,
    default=900,
    help="Length threshold (bp) below which CR2 is classified as remnant/reduced (default: 900)",
)
parser.add_argument(
    "--parsimony_mode",
    choices=["tdrl", "fitch"],
    default="tdrl",
    help="Parsimony cost model for CR structural transitions: 'tdrl' (Sankoff TDRL step-matrix, default) or 'fitch' (unordered equal weights)",
)
parser.add_argument(
    "--state",
    type=str,
    default="results/08_phylogeny/IQtree/IQtree.state",
    help="Path to IQ-TREE ancestral state file generated with --ancestral (default: results/08_phylogeny/IQtree/IQtree.state)",
)
parser.add_argument(
    "--method",
    choices=["ml", "exclusive"],
    default="ml",
    help="Method for molecular synapomorphies: 'ml' (IQ-TREE ancestral states, default) or 'exclusive' (strict CI=1 diagnostic sites)",
)
parser.add_argument(
    "--min_pp",
    type=float,
    default=0.95,
    help="Minimum posterior probability for parent and child ancestral states in ML mode (default: 0.95)",
)
args = parser.parse_args()

VALID_BASES = {"A", "C", "G", "T"}

CR_STATES = ["ancestral_1CR", "duplicate_CR", "remnant_CR2", "triplicate_CR"]

TDRL_COST_MATRIX = {
    "ancestral_1CR": {"ancestral_1CR": 0, "duplicate_CR": 1, "remnant_CR2": 2, "triplicate_CR": 2},
    "duplicate_CR":  {"ancestral_1CR": 1, "duplicate_CR": 0, "remnant_CR2": 1, "triplicate_CR": 1},
    "remnant_CR2":   {"ancestral_1CR": 1, "duplicate_CR": 3, "remnant_CR2": 0, "triplicate_CR": 3},
    "triplicate_CR": {"ancestral_1CR": 2, "duplicate_CR": 1, "remnant_CR2": 2, "triplicate_CR": 0},
}


def read_manifest(manifest_path):

    records = []
    outgroups = []
    with open(manifest_path, newline="", encoding="utf-8") as csvfile:
        for row in csv.DictReader(csvfile):
            sp = row["species"].strip().replace(" ", "_")
            grp = row.get("group", "").strip().lower()
            acc = row.get("accession", "").strip()
            src = row.get("source", "").strip().lower()
            records.append({"species": sp, "group": grp, "accession": acc, "source": src})
            if grp == "outgroup":
                outgroups.append(sp)
    return records, outgroups


def load_and_root_tree(tree_path, outgroups):
    tree = Phylo.read(tree_path, "newick")

    iq_counter = 1
    for clade in tree.find_clades(order="preorder"):
        if clade.is_terminal():
            clade._iqtree_node = clade.name
        else:
            clade._iqtree_node = f"Node{iq_counter}"
            iq_counter += 1

    if outgroups:
        present = [t.name for t in tree.get_terminals() if t.name in outgroups]
        if present:
            tree.root_with_outgroup(*present)
    tree.ladderize()

    node_meta = {}
    internal_counter = 1
    for clade in tree.find_clades(order="preorder"):
        if clade.is_terminal():
            nid = clade.name
            support = ""
        else:
            nid = f"N{internal_counter}"
            internal_counter += 1
            if clade.name:
                support = str(clade.name)
            elif clade.confidence is not None:
                support = str(clade.confidence)
            else:
                support = ""
        clade._node_id = nid
        if not hasattr(clade, "_iqtree_node"):
            clade._iqtree_node = "Node1"
        node_meta[nid] = {
            "node_id": nid,
            "iqtree_node": clade._iqtree_node,
            "is_terminal": clade.is_terminal(),
            "support": support,
            "branch_length": float(clade.branch_length) if clade.branch_length is not None else 0.0,
            "tips": [t.name for t in clade.get_terminals()],
        }
    return tree, node_meta



def parse_partitions(partitions_path):
    partitions = []
    pattern = re.compile(r"charset\s+(\S+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;", re.IGNORECASE)
    with open(partitions_path, "r", encoding="utf-8") as f:
        for line in f:
            m = pattern.search(line)
            if m:
                partitions.append((m.group(1), int(m.group(2)), int(m.group(3))))
    if not partitions:
        raise ValueError(f"No charset partitions found in {partitions_path}")
    return partitions


def build_pos_to_gene(partitions, seq_len):
    pos_map = [None] * seq_len
    for gene, start_1, end_1 in partitions:
        for pos_1 in range(start_1, min(end_1, seq_len) + 1):
            pos_map[pos_1 - 1] = (gene, pos_1 - start_1 + 1)
    return pos_map


def parse_iqtree_state(state_path, partitions):

    if not os.path.exists(state_path):
        raise FileNotFoundError(
            f"IQ-TREE ancestral state file not found: {state_path}. "
            "Run scripts/08_phylogeny.py (with --ancestral) first, or pass --method exclusive."
        )

    part_offsets = {idx + 1: start_1 - 1 for idx, (_, start_1, _) in enumerate(partitions)}
    states_by_node = {}
    header = None

    with open(state_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if header is None:
                header = {name: i for i, name in enumerate(cols)}
                continue

            node = cols[header["Node"]]
            site_1 = int(cols[header["Site"]])
            if "Part" in header:
                part_id = int(cols[header["Part"]])
                col_0 = part_offsets.get(part_id, 0) + (site_1 - 1)
            else:
                col_0 = site_1 - 1

            state = cols[header["State"]].upper()
            probs = []
            for base_col in ("p_A", "p_C", "p_G", "p_T"):
                if base_col in header:
                    probs.append(float(cols[header[base_col]]))
            pp = max(probs) if probs else 1.0

            if node not in states_by_node:
                states_by_node[node] = {}
            states_by_node[node][col_0] = (state, pp)

    return states_by_node


def find_molecular_synapomorphies_ml(tree, node_meta, alignment_path, partitions_path, state_path, min_pp=0.95):
    alignment = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(alignment_path, "fasta")
    }
    if not alignment:
        raise ValueError(f"Empty alignment: {alignment_path}")

    seq_len = len(next(iter(alignment.values())))
    partitions = parse_partitions(partitions_path)
    pos_map = build_pos_to_gene(partitions, seq_len)
    states_by_node = parse_iqtree_state(state_path, partitions)

    branch_counts = {nid: Counter() for nid in node_meta}
    diagnostic_sites = []

    def get_state(clade, col):
        if clade.is_terminal():
            seq = alignment.get(clade.name)
            if not seq or col >= len(seq):
                return "-", 0.0
            b = seq[col]
            return (b, 1.0) if b in VALID_BASES else (b, 0.0)
        iq_node = getattr(clade, "_iqtree_node", "Node1")
        return states_by_node.get(iq_node, {}).get(col, ("-", 0.0))

    def walk(clade):
        for ch in clade.clades:
            cid = ch._node_id
            in_tips = ";".join(sorted(node_meta[cid]["tips"]))
            kind = "autapomorphy" if ch.is_terminal() else "synapomorphy"

            for col in range(seq_len):
                gene_info = pos_map[col]
                if gene_info is None:
                    continue
                p_base, p_pp = get_state(clade, col)
                c_base, c_pp = get_state(ch, col)

                if (
                    p_base in VALID_BASES
                    and c_base in VALID_BASES
                    and p_base != c_base
                    and p_pp >= min_pp
                    and c_pp >= min_pp
                ):
                    gene_name, gene_pos = gene_info
                    branch_counts[cid][gene_name] += 1
                    diagnostic_sites.append({
                        "node_id": cid,
                        "kind": kind,
                        "clade_tips": in_tips,
                        "gene": gene_name,
                        "aln_pos_1based": col + 1,
                        "gene_pos_1based": gene_pos,
                        "derived_base": c_base,
                        "outside_bases": f"anc:{p_base}(pp={p_pp:.3f})->der:{c_base}(pp={c_pp:.3f})",
                    })
            walk(ch)

    walk(tree.root)
    return branch_counts, diagnostic_sites


def find_molecular_synapomorphies(tree, node_meta, alignment_path, partitions_path):

    alignment = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(alignment_path, "fasta")
    }
    if not alignment:
        raise ValueError(f"Empty alignment: {alignment_path}")

    seq_len = len(next(iter(alignment.values())))
    partitions = parse_partitions(partitions_path)
    pos_map = build_pos_to_gene(partitions, seq_len)

    all_tips = set(alignment.keys())
    root_id = tree.root._node_id
    target_nodes = [nid for nid in node_meta if nid != root_id]
    clade_tips_map = {nid: set(node_meta[nid]["tips"]) for nid in target_nodes}
    outside_tips_map = {nid: all_tips - clade_tips_map[nid] for nid in target_nodes}

    branch_counts = {nid: Counter() for nid in node_meta}
    diagnostic_sites = []

    for col in range(seq_len):
        gene_info = pos_map[col]
        if gene_info is None:
            continue
        gene_name, gene_pos = gene_info
        col_bases = {sp: seq[col] for sp, seq in alignment.items()}

        for nid in target_nodes:
            in_tips = clade_tips_map[nid]
            out_tips = outside_tips_map[nid]

            in_bases = [col_bases[sp] for sp in in_tips if sp in col_bases]
            if not in_bases or any(b not in VALID_BASES for b in in_bases):
                continue
            in_set = set(in_bases)
            if len(in_set) != 1:
                continue
            derived = next(iter(in_set))

            out_bases = [col_bases[sp] for sp in out_tips if sp in col_bases and col_bases[sp] in VALID_BASES]
            if not out_bases or derived in out_bases:
                continue

            branch_counts[nid][gene_name] += 1
            outside_summary = ",".join(f"{b}:{cnt}" for b, cnt in sorted(Counter(out_bases).items()))
            diagnostic_sites.append({
                "node_id": nid,
                "kind": "autapomorphy" if node_meta[nid]["is_terminal"] else "synapomorphy",
                "clade_tips": ";".join(sorted(in_tips)),
                "gene": gene_name,
                "aln_pos_1based": col + 1,
                "gene_pos_1based": gene_pos,
                "derived_base": derived,
                "outside_bases": outside_summary,
            })

    return branch_counts, diagnostic_sites



def short_tail_token(feature):

    ftype = feature.type
    genes = feature.qualifiers.get("gene", [])
    products = feature.qualifiers.get("product", [])
    notes = feature.qualifiers.get("note", [])
    raw = (genes[0] if genes else (products[0] if products else (notes[0] if notes else ftype))).strip()
    low = raw.lower()
    strand = "-" if feature.location.strand == -1 else "+"

    if ftype == "D-loop":
        lbl = (notes[0] if notes else "CR1").strip()
        return f"{lbl}({strand})"
    if "cytb" in low or "cob" in low:
        return f"CytB({strand})"
    if "nd6" in low or "nad6" in low:
        return f"ND6({strand})"
    if ftype == "tRNA":
        if "thr" in low or low.startswith("trnt"):
            return f"trnT({strand})"
        if "pro" in low or low.startswith("trnp"):
            suffix = "2" if "2" in low else ""
            return f"trnP{suffix}({strand})"
        if "glu" in low or low.startswith("trne"):
            suffix = "2" if "2" in low else ""
            return f"trnE{suffix}({strand})"
    return f"{raw}({strand})"


def extract_structural_features(species_list, gb_dir, cr2_remnant_threshold=900):
    structural = {}
    for sp in species_list:
        gb_path = os.path.join(gb_dir, f"{sp}.gb")
        if not os.path.exists(gb_path):
            raise FileNotFoundError(f"GenBank file not found: {gb_path}")

        rec = SeqIO.read(gb_path, "genbank")
        feats = sorted(
            [f for f in rec.features if f.type in ("CDS", "rRNA", "tRNA", "D-loop")],
            key=lambda x: int(x.location.start),
        )

        crs = []
        trn_pro_count = 0
        trn_glu_count = 0
        tail_tokens = []
        in_tail = False

        for f in feats:
            tok = short_tail_token(f)
            if tok.startswith("CytB("):
                in_tail = True
            if in_tail:
                tail_tokens.append(tok)

            if f.type == "D-loop":
                lbl = (f.qualifiers.get("note") or f.qualifiers.get("product") or [f"CR{len(crs) + 1}"])[0]
                crs.append((lbl, len(f.extract(rec.seq))))
            elif f.type == "tRNA":
                if tok.startswith("trnP"):
                    trn_pro_count += 1
                elif tok.startswith("trnE"):
                    trn_glu_count += 1

        n_cr = len(crs)
        cr_lengths = [length for _, length in crs]
        if n_cr == 1:
            cr_state = "ancestral_1CR"
        elif n_cr == 2:
            cr_state = "remnant_CR2" if cr_lengths[1] < cr2_remnant_threshold else "duplicate_CR"
        elif n_cr >= 3:
            cr_state = "triplicate_CR"
        else:
            cr_state = "unknown"

        trnpe_dup = "yes" if (trn_pro_count > 1 or trn_glu_count > 1) else "no"
        structural[sp] = {
            "species": sp,
            "genome_len": len(rec.seq),
            "n_cr": n_cr,
            "cr_details": "; ".join(f"{lbl}:{ln}bp" for lbl, ln in crs),
            "cr_state": cr_state,
            "trnP_count": trn_pro_count,
            "trnE_count": trn_glu_count,
            "trnPE_duplicated": trnpe_dup,
            "tail_gene_order": " -> ".join(tail_tokens),
        }
    return structural


def sankoff_mpr_parsimony(tree, tip_states, states, cost_matrix=None):
    inf = 10**9
    k = len(states)
    s_idx = {s: i for i, s in enumerate(states)}

    def edge_cost(i, j):
        if cost_matrix is None:
            return 0 if i == j else 1
        return cost_matrix[states[i]][states[j]]

    down_cost = {}

    def bottom_up(clade):
        nid = clade._node_id
        if clade.is_terminal():
            obs = s_idx.get(tip_states.get(nid))
            costs = [inf] * k
            if obs is not None:
                costs[obs] = 0
            down_cost[nid] = costs
            return costs
        child_costs = [bottom_up(ch) for ch in clade.clades]
        costs = [0] * k
        for i in range(k):
            total = 0
            for cc in child_costs:
                total += min(cc[j] + edge_cost(i, j) for j in range(k))
            costs[i] = total
        down_cost[nid] = costs
        return costs

    bottom_up(tree.root)

    up_cost = {tree.root._node_id: [0] * k}

    def top_down(clade):
        p_id = clade._node_id
        p_up = up_cost[p_id]
        children = clade.clades
        for idx_c, ch in enumerate(children):
            c_id = ch._node_id
            siblings = [s for idx_s, s in enumerate(children) if idx_s != idx_c]
            c_up = [inf] * k
            for i_child in range(k):
                best = inf
                for i_par in range(k):
                    c_par = p_up[i_par] + edge_cost(i_par, i_child)
                    for sib in siblings:
                        sc = down_cost[sib._node_id]
                        c_par += min(sc[j] + edge_cost(i_par, j) for j in range(k))
                    if c_par < best:
                        best = c_par
                c_up[i_child] = best
            up_cost[c_id] = c_up
            top_down(ch)

    top_down(tree.root)

    mpr_sets = {}
    for clade in tree.find_clades(order="preorder"):
        nid = clade._node_id
        tot = [down_cost[nid][i] + up_cost[nid][i] for i in range(k)]
        best_nid = min(tot)
        mpr_sets[nid] = {states[i] for i in range(k) if tot[i] == best_nid}
    return mpr_sets


def describe_cr_transition(parent_states, child_states):
    if parent_states == child_states:
        return None
    if parent_states & child_states:
        return None

    p_str = "/".join(sorted(parent_states))
    c_str = "/".join(sorted(child_states))

    if child_states == {"duplicate_CR"} and "ancestral_1CR" in parent_states:
        return "+CR2 duplication"
    if child_states == {"remnant_CR2"} and "duplicate_CR" in parent_states:
        return "CR2 reduction (<900 bp)"
    if child_states == {"remnant_CR2"} and "ancestral_1CR" in parent_states:
        return "+CR2 (reduced)"
    if child_states == {"triplicate_CR"}:
        return "+CR3 triplication"
    if child_states == {"ancestral_1CR"} and parent_states <= {"duplicate_CR", "remnant_CR2", "triplicate_CR"}:
        return "CR2 loss (reversion to 1 CR)"
    return f"CR shift ({p_str} -> {c_str})"


def infer_structural_events(tree, structural_by_species, parsimony_mode="tdrl"):
    cr_tip_states = {sp: info["cr_state"] for sp, info in structural_by_species.items()}
    cost_mat = TDRL_COST_MATRIX if parsimony_mode == "tdrl" else None
    cr_sets = sankoff_mpr_parsimony(tree, cr_tip_states, CR_STATES, cost_matrix=cost_mat)

    dup_tip_states = {sp: info["trnPE_duplicated"] for sp, info in structural_by_species.items()}
    dup_sets = sankoff_mpr_parsimony(tree, dup_tip_states, ["no", "yes"], cost_matrix=None)

    events_by_node = {nid: [] for nid in cr_sets}

    def walk(clade):
        p_id = clade._node_id
        for ch in clade.clades:
            c_id = ch._node_id
            cr_evt = describe_cr_transition(cr_sets[p_id], cr_sets[c_id])
            if cr_evt:
                events_by_node[c_id].append(cr_evt)

            if not (dup_sets[p_id] & dup_sets[c_id]):
                if dup_sets[c_id] == {"yes"}:
                    events_by_node[c_id].append("+trnP/trnE duplication")
                elif dup_sets[c_id] == {"no"}:
                    events_by_node[c_id].append("trnP/trnE dup loss")

            walk(ch)

    walk(tree.root)
    return cr_sets, dup_sets, events_by_node


def write_outputs(
    out_dir,
    tree,
    node_meta,
    branch_counts,
    diagnostic_sites,
    structural_by_species,
    cr_sets,
    events_by_node,
    outgroups,
):
    os.makedirs(out_dir, exist_ok=True)

    branch_tsv = os.path.join(out_dir, "synapomorphies_by_branch.tsv")
    branches_payload = {}
    with open(branch_tsv, "w", encoding="utf-8") as f:
        f.write(
            "node_id\tis_terminal\tsupport\tbranch_length\tcr_fitch_state\t"
            "structural_events\tmolecular_syn_count\ttop_genes\tclade_tips\n"
        )
        for nid, meta in node_meta.items():
            counts = branch_counts[nid]
            mol_total = sum(counts.values())
            top_genes = ";".join(f"{g}:{c}" for g, c in counts.most_common())
            struct_evts = events_by_node.get(nid, [])
            cr_state_str = "|".join(sorted(cr_sets[nid]))
            tips_str = ";".join(meta["tips"])

            f.write(
                f"{nid}\t{meta['is_terminal']}\t{meta['support']}\t{meta['branch_length']:.6f}\t"
                f"{cr_state_str}\t{'; '.join(struct_evts) if struct_evts else '-'}\t"
                f"{mol_total}\t{top_genes if top_genes else '-'}\t{tips_str}\n"
            )

            branches_payload[nid] = {
                "node_id": nid,
                "is_terminal": meta["is_terminal"],
                "support": meta["support"],
                "branch_length": meta["branch_length"],
                "tips": meta["tips"],
                "cr_fitch_state": sorted(cr_sets[nid]),
                "structural_events": struct_evts,
                "molecular_total": mol_total,
                "molecular_by_gene": dict(counts.most_common()),
            }

    sites_tsv = os.path.join(out_dir, "molecular_sites.tsv")
    with open(sites_tsv, "w", encoding="utf-8") as f:
        f.write("node_id\tkind\tgene\taln_pos_1based\tgene_pos_1based\tderived_base\toutside_bases\tclade_tips\n")
        for s in diagnostic_sites:
            f.write(
                f"{s['node_id']}\t{s['kind']}\t{s['gene']}\t{s['aln_pos_1based']}\t"
                f"{s['gene_pos_1based']}\t{s['derived_base']}\t{s['outside_bases']}\t{s['clade_tips']}\n"
            )

    struct_tsv = os.path.join(out_dir, "structural_characters.tsv")
    with open(struct_tsv, "w", encoding="utf-8") as f:
        f.write("species\tgenome_len\tn_cr\tcr_state\tcr_details\ttrnP_count\ttrnE_count\ttrnPE_duplicated\ttail_gene_order\n")
        for _, info in structural_by_species.items():
            f.write(
                f"{info['species']}\t{info['genome_len']}\t{info['n_cr']}\t{info['cr_state']}\t"
                f"{info['cr_details']}\t{info['trnP_count']}\t{info['trnE_count']}\t"
                f"{info['trnPE_duplicated']}\t{info['tail_gene_order']}\n"
            )

    tree_copy = copy.deepcopy(tree)
    for clade in tree_copy.find_clades(order="preorder"):
        nid = getattr(clade, "_node_id", None)
        if not clade.is_terminal() and nid:
            mol_total = sum(branch_counts[nid].values())
            sup = node_meta[nid]["support"]
            struct_tag = "|".join(events_by_node.get(nid, []))
            label = f"{nid}"
            if sup:
                label += f"[{sup}]"
            label += f"_mol={mol_total}"
            if struct_tag:
                label += f"_struct={struct_tag.replace(' ', '_')}"
            clade.name = label
            clade.confidence = None
    nwk_buf = StringIO()
    Phylo.write(tree_copy, nwk_buf, "newick")
    rooted_nwk_annotated = nwk_buf.getvalue().strip()

    tree_nwk_path = os.path.join(out_dir, "tree_annotated.nwk")
    with open(tree_nwk_path, "w", encoding="utf-8") as f:
        f.write(rooted_nwk_annotated + "\n")

    plain_buf = StringIO()
    Phylo.write(tree, plain_buf, "newick")
    rooted_nwk_plain = plain_buf.getvalue().strip()

    json_path = os.path.join(out_dir, "synapomorphies.json")
    payload = {
        "outgroups": outgroups,
        "rooted_newick": rooted_nwk_plain,
        "annotated_newick": rooted_nwk_annotated,
        "branches": branches_payload,
        "structural_by_species": structural_by_species,
        "total_diagnostic_sites": len(diagnostic_sites),
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)

    print(f"[Done] Wrote {branch_tsv}")
    print(f"[Done] Wrote {sites_tsv} ({len(diagnostic_sites)} diagnostic sites)")
    print(f"[Done] Wrote {struct_tsv}")
    print(f"[Done] Wrote {tree_nwk_path}")
    print(f"[Done] Wrote {json_path}")


def main():
    manifest_records, outgroups = read_manifest(args.manifest)
    species_list = [r["species"] for r in manifest_records]

    print(f"[Init] Species ({len(species_list)}): {', '.join(species_list)}")
    print(f"[Init] Outgroup(s): {', '.join(outgroups) if outgroups else 'None'}")

    tree, node_meta = load_and_root_tree(args.tree, outgroups)
    if args.method == "ml":
        print(f"[Molecular] Using ML ancestral states from {args.state} (min_pp={args.min_pp})")
        branch_counts, diagnostic_sites = find_molecular_synapomorphies_ml(
            tree, node_meta, args.alignment, args.partitions, args.state, min_pp=args.min_pp
        )
    else:
        print("[Molecular] Using strict exclusive diagnostic sites (CI=1)")
        branch_counts, diagnostic_sites = find_molecular_synapomorphies(
            tree, node_meta, args.alignment, args.partitions
        )

    structural_by_species = extract_structural_features(
        species_list, args.gb_dir, cr2_remnant_threshold=args.cr2_remnant_threshold
    )
    cr_sets, _, events_by_node = infer_structural_events(
        tree, structural_by_species, parsimony_mode=args.parsimony_mode
    )

    write_outputs(
        args.out,
        tree,
        node_meta,
        branch_counts,
        diagnostic_sites,
        structural_by_species,
        cr_sets,
        events_by_node,
        outgroups,
    )


if __name__ == "__main__":
    main()
