import os
import csv
import math
import argparse
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Wedge, Patch
from matplotlib.lines import Line2D
from Bio import Phylo, SeqIO


parser = argparse.ArgumentParser(
    description="Ancestral State Reconstruction (Sankoff/Fitch Parsimony + Mk Maximum Likelihood) of mitogenome Control Region arrangements"
)
parser.add_argument(
    "--tree",
    type=str,
    default="results/08_phylogeny/IQtree/IQtree.treefile",
    help="Path to IQ-TREE Newick treefile (default: results/08_phylogeny/IQtree/IQtree.treefile)",
)
parser.add_argument(
    "--gb_dir",
    type=str,
    default="results/07_dloop",
    help="Directory containing annotated GenBank (.gb) files (default: results/07_dloop)",
)
parser.add_argument(
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Path to sampling manifest CSV (default: manifest/sampling.csv)",
)
parser.add_argument(
    "-o",
    "--output_dir",
    type=str,
    default="results/12_ancestral_reconstruction",
    help="Output directory for ASR figures and summary TSV (default: results/12_ancestral_reconstruction)",
)
parser.add_argument(
    "--cr2_remnant_threshold",
    type=int,
    default=900,
    help="Length threshold (bp) below which CR2 is classified as remnant/reduced (default: 900)",
)
parser.add_argument(
    "--low_support_threshold",
    type=float,
    default=95.0,
    help="UFBoot support threshold (%%) below which internal nodes show a black circle (default: 95.0)",
)
parser.add_argument(
    "--dpi",
    type=int,
    default=300,
    help="Resolution in DPI for PNG outputs (default: 300)",
)
parser.add_argument(
    "--parsimony_mode",
    choices=["tdrl", "fitch"],
    default="tdrl",
    help="Parsimony cost model: 'tdrl' (Sankoff TDRL step-matrix, default) or 'fitch' (equal weights)",
)
parser.add_argument(
    "--ingroup_label",
    type=str,
    default="Ingroup",
    help="Right-side bracket label for ingroup taxa (default: Ingroup)",
)
parser.add_argument(
    "--outgroup_label",
    type=str,
    default="Outgroup",
    help="Right-side bracket label for outgroup taxa (default: Outgroup)",
)
args = parser.parse_args()


STATES = ["ancestral_1CR", "duplicate_CR", "remnant_CR2", "triplicate_CR"]
STATE_IDX = {s: i for i, s in enumerate(STATES)}
K = len(STATES)

TDRL_COST_MATRIX = np.array([
    [0.0, 1.0, 2.0, 2.0],
    [1.0, 0.0, 1.0, 1.0],
    [1.0, 3.0, 0.0, 3.0],
    [2.0, 1.0, 2.0, 0.0],
], dtype=float)

STATE_META = {
    "ancestral_1CR": {"label": "Ancestral state (1 CR)", "color": "#FFFFFF"},
    "duplicate_CR": {"label": "Duplicate CR (CR1 + CR2)", "color": "#1D2B88"},
    "remnant_CR2": {"label": "Remnant CR2 (reduced)", "color": "#2E8B3C"},
    "triplicate_CR": {"label": "Triplicate CR (CR1 + CR2 + CR3)", "color": "#26A69A"},
}



def read_manifest(manifest_path):

    meta = {}
    outgroups = []
    with open(manifest_path, newline="", encoding="utf-8") as csvfile:
        for row in csv.DictReader(csvfile):
            sp = row["species"].strip().replace(" ", "_")
            grp = row.get("group", "").strip().lower()
            acc = row.get("accession", "").strip()
            meta[sp] = {"group": grp, "accession": acc}
            if grp == "outgroup":
                outgroups.append(sp)
    return meta, outgroups


def infer_cr_states(species_list, gb_dir, cr2_remnant_threshold=900):
    tip_states = {}
    for sp in species_list:
        gb_path = os.path.join(gb_dir, f"{sp}.gb")
        if not os.path.exists(gb_path):
            raise FileNotFoundError(f"GenBank file not found: {gb_path}")
        rec = SeqIO.read(gb_path, "genbank")
        dloops = sorted(
            [f for f in rec.features if f.type == "D-loop"],
            key=lambda x: int(x.location.start),
        )
        cr_lens = [len(f.extract(rec.seq)) for f in dloops]
        n_cr = len(cr_lens)
        if n_cr <= 1:
            tip_states[sp] = "ancestral_1CR"
        elif n_cr == 2:
            tip_states[sp] = "remnant_CR2" if cr_lens[1] < cr2_remnant_threshold else "duplicate_CR"
        else:
            tip_states[sp] = "triplicate_CR"
    return tip_states


def parse_support_values(clade):
    raw = str(clade.name) if clade.name else (str(clade.confidence) if clade.confidence is not None else "")
    if "/" in raw:
        parts = raw.split("/")
        try:
            return float(parts[0]), float(parts[1])
        except ValueError:
            return None, None
    try:
        val = float(raw)
        return None, val
    except ValueError:
        return None, None


def load_rooted_tree(tree_path, outgroups):
    tree = Phylo.read(tree_path, "newick")
    if outgroups:
        present = [t.name for t in tree.get_terminals() if t.name in outgroups]
        if present:
            tree.root_with_outgroup(*present)
    tree.ladderize()

    internal_counter = 1
    for clade in tree.find_clades(order="preorder"):
        if clade.is_terminal():
            clade._node_id = clade.name
        else:
            clade._node_id = f"N{internal_counter}"
            internal_counter += 1
    return tree



def compute_mpr_parsimony(tree, tip_states, parsimony_mode="tdrl"):
    inf = 10**9
    cost_mat = TDRL_COST_MATRIX if parsimony_mode == "tdrl" else (1.0 - np.eye(K, dtype=float))
    down_cost = {}

    def bottom_up(clade):
        nid = clade._node_id
        if clade.is_terminal():
            obs = STATE_IDX[tip_states[nid]]
            costs = np.full(K, inf, dtype=float)
            costs[obs] = 0.0
            down_cost[nid] = costs
            return costs

        child_costs = [bottom_up(ch) for ch in clade.clades]
        costs = np.zeros(K, dtype=float)
        for i in range(K):
            total = 0.0
            for cc in child_costs:
                best_c = min(cc[j] + cost_mat[i, j] for j in range(K))
                total += best_c
            costs[i] = total
        down_cost[nid] = costs
        return costs

    bottom_up(tree.root)

    up_cost = {tree.root._node_id: np.zeros(K, dtype=float)}

    def top_down(clade):
        p_id = clade._node_id
        p_up = up_cost[p_id]
        children = clade.clades
        for idx_c, ch in enumerate(children):
            c_id = ch._node_id
            siblings = [s for idx_s, s in enumerate(children) if idx_s != idx_c]
            c_up = np.full(K, inf, dtype=float)
            for i_child in range(K):
                best = inf
                for i_par in range(K):
                    cost_par = p_up[i_par] + cost_mat[i_par, i_child]
                    for sib in siblings:
                        sc = down_cost[sib._node_id]
                        cost_par += min(sc[j] + cost_mat[i_par, j] for j in range(K))
                    if cost_par < best:
                        best = cost_par
                c_up[i_child] = best
            up_cost[c_id] = c_up
            top_down(ch)

    top_down(tree.root)

    min_total = float(np.min(down_cost[tree.root._node_id]))
    mpr_sets = {}
    for clade in tree.find_clades(order="preorder"):
        nid = clade._node_id
        tot = down_cost[nid] + up_cost[nid]
        best_nid = float(np.min(tot))
        mpr_sets[nid] = [STATES[i] for i in range(K) if abs(tot[i] - best_nid) < 1e-6]

    return mpr_sets, int(round(min_total))


def detect_duplication_events(tree, mpr_sets):
    star_nodes = {}

    def walk(clade):
        p_set = set(mpr_sets[clade._node_id])
        for ch in clade.clades:
            c_id = ch._node_id
            c_set = set(mpr_sets[c_id])
            if "triplicate_CR" in c_set and "triplicate_CR" not in p_set:
                star_nodes[c_id] = "Triplication event (CR3)"
            elif "duplicate_CR" in c_set and not ({"duplicate_CR", "triplicate_CR"} & p_set):
                star_nodes[c_id] = "Duplication event (CR2)"
            elif "remnant_CR2" in c_set and p_set == {"ancestral_1CR"}:
                star_nodes[c_id] = "Duplication event (CR2)"
            walk(ch)

    walk(tree.root)
    return star_nodes


def mk_rate_matrix(q, k=K):
    mat = np.full((k, k), q, dtype=float)
    np.fill_diagonal(mat, -(k - 1) * q)
    return mat


def compute_ml_asr(tree, tip_states):

    pi = np.full(K, 1.0 / K, dtype=float)

    def likelihood_passes(q):
        q_mat = mk_rate_matrix(q)
        trans_mats = {}
        for clade in tree.find_clades(order="preorder"):
            if clade is not tree.root:
                bl = float(clade.branch_length) if clade.branch_length is not None else 1e-6
                bl = max(bl, 1e-6)
                trans_mats[clade._node_id] = expm(q_mat * bl)

        up_lik = {}
        log_scales = 0.0

        def postorder(clade):
            nonlocal log_scales
            nid = clade._node_id
            if clade.is_terminal():
                vec = np.zeros(K, dtype=float)
                vec[STATE_IDX[tip_states[nid]]] = 1.0
                up_lik[nid] = vec
                return vec

            vec = np.ones(K, dtype=float)
            for ch in clade.clades:
                c_vec = postorder(ch)
                p_mat = trans_mats[ch._node_id]
                vec *= (p_mat @ c_vec)

            s = float(np.sum(vec))
            if s > 0:
                vec /= s
                log_scales += math.log(s)
            up_lik[nid] = vec
            return vec

        root_lik = postorder(tree.root)
        root_total = float(np.dot(pi, root_lik))
        total_loglik = math.log(max(root_total, 1e-300)) + log_scales

        down_lik = {tree.root._node_id: pi.copy()}

        def preorder(clade):
            p_id = clade._node_id
            p_down = down_lik[p_id]
            children = clade.clades
            for idx_c, ch in enumerate(children):
                c_id = ch._node_id
                p_mat_c = trans_mats[c_id]

                parent_other = p_down.copy()
                for idx_s, sib in enumerate(children):
                    if idx_s != idx_c:
                        p_mat_s = trans_mats[sib._node_id]
                        parent_other *= (p_mat_s @ up_lik[sib._node_id])

                c_down = parent_other @ p_mat_c
                s = float(np.sum(c_down))
                if s > 0:
                    c_down /= s
                down_lik[c_id] = c_down
                preorder(ch)

        preorder(tree.root)

        marginals = {}
        for clade in tree.find_clades(order="preorder"):
            nid = clade._node_id
            post = up_lik[nid] * down_lik[nid]
            s = float(np.sum(post))
            marginals[nid] = post / s if s > 0 else pi.copy()

        return total_loglik, marginals

    res = minimize_scalar(lambda q: -likelihood_passes(q)[0], bounds=(1e-4, 20.0), method="bounded")
    q_hat = float(res.x)
    best_loglik, marginals = likelihood_passes(q_hat)
    return q_hat, best_loglik, marginals


def compute_tree_layout(tree):

    terminals = tree.get_terminals()
    n_tips = len(terminals)
    y_coords = {tip: float(n_tips - 1 - idx) for idx, tip in enumerate(terminals)}

    def calc_y(clade):
        if clade in y_coords:
            return y_coords[clade]
        ys = [calc_y(ch) for ch in clade.clades]
        y_coords[clade] = 0.5 * (min(ys) + max(ys))
        return y_coords[clade]

    calc_y(tree.root)

    depths = {}

    def calc_height(clade):
        if clade.is_terminal():
            depths[clade] = 0
            return 0
        h = 1 + max(calc_height(ch) for ch in clade.clades)
        depths[clade] = h
        return h

    max_h = calc_height(tree.root)
    x_scale = 1.45
    x_coords = {}
    for clade in tree.find_clades(order="preorder"):
        x_coords[clade] = float(max_h - depths[clade]) * x_scale
    return x_coords, y_coords, float(max_h) * x_scale


def draw_striped_horizontal_branch(ax, x0, x1, y, state_list, total_height=0.14):
    n = len(state_list)
    stripe_h = total_height / n
    y_bottom = y - total_height * 0.5

    for idx, st in enumerate(state_list):
        col = STATE_META[st]["color"]
        rect = Rectangle(
            (x0, y_bottom + idx * stripe_h),
            x1 - x0,
            stripe_h,
            facecolor=col,
            edgecolor="#111111",
            linewidth=0.85,
            zorder=3,
        )
        ax.add_patch(rect)


def draw_striped_vertical_connector(ax, x, y0, y1, state_list, total_width=0.065):
    y_low, y_high = min(y0, y1), max(y0, y1)
    n = len(state_list)
    stripe_w = total_width / n
    x_left = x - total_width * 0.5

    for idx, st in enumerate(state_list):
        col = STATE_META[st]["color"]
        rect = Rectangle(
            (x_left + idx * stripe_w, y_low),
            stripe_w,
            y_high - y_low,
            facecolor=col,
            edgecolor="#111111",
            linewidth=0.85,
            zorder=2,
        )
        ax.add_patch(rect)


def draw_tips_and_brackets(
    ax, tree, x_coords, y_coords, max_x, tip_states, manifest_meta,
    ingroup_label="Ingroup", outgroup_label="Outgroup"
):
    sq_x = max_x + 0.16
    sq_w = 0.16
    sq_h = 0.34
    txt_x = sq_x + sq_w + 0.10

    ingroup_ys = []
    outgroup_ys = []

    for tip in tree.get_terminals():
        sp = tip.name
        ty = y_coords[tip]
        tx = x_coords[tip]
        st = tip_states[sp]
        col = STATE_META[st]["color"]
        info = manifest_meta.get(sp, {})
        acc = info.get("accession", "")
        grp = info.get("group", "ingroup")

        if grp == "outgroup":
            outgroup_ys.append(ty)
        else:
            ingroup_ys.append(ty)

        if tx < sq_x:
            ax.plot([tx, sq_x], [ty, ty], color="#111111", linewidth=1.2, zorder=2)

        sq = Rectangle(
            (sq_x, ty - sq_h * 0.5),
            sq_w,
            sq_h,
            facecolor=col,
            edgecolor="#111111",
            linewidth=1.1,
            zorder=4,
        )
        ax.add_patch(sq)

        sp_disp = sp.replace("_", " ")
        label_str = rf"{acc}  $\it{{{sp_disp.replace(' ', r'\ ')}}}$" if acc else rf"$\it{{{sp_disp.replace(' ', r'\ ')}}}$"
        ax.text(txt_x, ty, label_str, ha="left", va="center", fontsize=10.2, color="#111111", zorder=5)

    brk_x = max_x + 6.40
    if ingroup_ys:
        y_lo, y_hi = min(ingroup_ys) - 0.25, max(ingroup_ys) + 0.25
        ax.plot([brk_x, brk_x + 0.06, brk_x + 0.06, brk_x], [y_lo, y_lo, y_hi, y_hi], color="#444444", linewidth=1.4)
        ax.text(
            brk_x + 0.12,
            0.5 * (y_lo + y_hi),
            ingroup_label,
            ha="left",
            va="center",
            fontsize=10.0,
            fontweight="bold",
            color="#333333",
        )
    if outgroup_ys:
        y_lo, y_hi = min(outgroup_ys) - 0.25, max(outgroup_ys) + 0.25
        ax.plot([brk_x, brk_x + 0.06, brk_x + 0.06, brk_x], [y_lo, y_lo, y_hi, y_hi], color="#444444", linewidth=1.4)
        ax.text(
            brk_x + 0.12,
            0.5 * (y_lo + y_hi),
            outgroup_label,
            ha="left",
            va="center",
            fontsize=9.5,
            fontstyle="italic",
            color="#444444",
        )



def plot_fitch_asr_tree(
    tree, tip_states, mpr_sets, star_nodes, manifest_meta, out_dir,
    low_support_thr=95.0, dpi=300, parsimony_mode="tdrl",
    ingroup_label="Ingroup", outgroup_label="Outgroup"
):
    x_coords, y_coords, max_x = compute_tree_layout(tree)
    n_tips = len(tree.get_terminals())

    fig, ax = plt.subplots(figsize=(16.5, max(7.2, n_tips * 0.85)), dpi=dpi)
    ax.set_facecolor("white")

    def draw_node(clade):
        px = x_coords[clade]
        py = y_coords[clade]
        p_states = mpr_sets[clade._node_id]

        if not clade.is_terminal():
            ys = [y_coords[ch] for ch in clade.clades]
            draw_striped_vertical_connector(ax, px, min(ys), max(ys), p_states, total_width=0.065)

            sh, ufboot = parse_support_values(clade)
            has_low_circle = False
            if clade is not tree.root and ufboot is not None and ufboot < low_support_thr:
                circ = Circle((px, py), radius=0.075, facecolor="#111111", edgecolor="white", linewidth=0.8, zorder=7)
                ax.add_patch(circ)
                has_low_circle = True

            if clade is not tree.root and (sh is not None or ufboot is not None):
                sup_label = f"{sh:g}/{ufboot:g}" if (sh is not None and ufboot is not None) else f"{ufboot:g}"
                sup_x = px + (0.14 if has_low_circle else 0.09)
                ax.text(
                    sup_x,
                    py,
                    sup_label,
                    ha="left",
                    va="center",
                    fontsize=8.4,
                    fontweight="bold",
                    color="#222222",
                    zorder=8,
                )

        for ch in clade.clades:
            cx = x_coords[ch]
            cy = y_coords[ch]
            c_id = ch._node_id
            c_states = mpr_sets[c_id]

            draw_striped_horizontal_branch(ax, px, cx, cy, c_states, total_height=0.13)

            if c_id in star_nodes:
                star_x = px + 0.45 * (cx - px)
                ax.scatter(
                    [star_x],
                    [cy],
                    marker="*",
                    s=340,
                    color="#8E24AA",
                    edgecolors="#2A0038",
                    linewidths=0.8,
                    zorder=8,
                )

            draw_node(ch)

    draw_node(tree.root)
    draw_tips_and_brackets(
        ax, tree, x_coords, y_coords, max_x, tip_states, manifest_meta,
        ingroup_label=ingroup_label, outgroup_label=outgroup_label
    )

    legend_handles = [
        Line2D([0], [0], marker="*", color="w", label="Duplication / triplication event", markerfacecolor="#8E24AA", markeredgecolor="#2A0038", markersize=15),
        Patch(facecolor=STATE_META["ancestral_1CR"]["color"], edgecolor="#111111", linewidth=1.1, label=STATE_META["ancestral_1CR"]["label"]),
        Patch(facecolor=STATE_META["duplicate_CR"]["color"], edgecolor="#111111", linewidth=1.1, label=STATE_META["duplicate_CR"]["label"]),
        Patch(facecolor=STATE_META["remnant_CR2"]["color"], edgecolor="#111111", linewidth=1.1, label=STATE_META["remnant_CR2"]["label"]),
        Patch(facecolor=STATE_META["triplicate_CR"]["color"], edgecolor="#111111", linewidth=1.1, label=STATE_META["triplicate_CR"]["label"]),
        Line2D([0], [0], marker="o", color="w", label=f"UFBoot < {low_support_thr:.0f}%", markerfacecolor="#111111", markersize=8),
    ]
    legend_title = (
        "Parsimony Ancestral State (Sankoff TDRL)"
        if parsimony_mode == "tdrl"
        else "Parsimony Ancestral State (Fitch)"
    )
    ax.legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(0.01, 0.02),
        frameon=True,
        facecolor="white",
        edgecolor="#222222",
        fontsize=9.2,
        title=legend_title,
        title_fontsize=9.6,
    )

    ax.set_title(
        "Ancestral State Reconstruction (Parsimony) of Control Region Arrangements",
        fontsize=13.5,
        fontweight="bold",
        pad=12,
        color="#111111",
    )
    ax.set_xlim(-0.35, max_x + 8.6)
    ax.set_ylim(-0.85, n_tips - 0.15)
    ax.axis("off")

    os.makedirs(out_dir, exist_ok=True)
    png_path = os.path.join(out_dir, "asr_parsimony_tree.png")
    svg_path = os.path.join(out_dir, "asr_parsimony_tree.svg")
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Parsimony ASR] Saved {png_path} and {svg_path}")


def draw_pie_at_node(ax, x, y, probs, radius=0.14):
    start_deg = 90.0
    for idx, st in enumerate(STATES):
        p = float(probs[idx])
        if p <= 1e-4:
            continue
        sweep = p * 360.0
        wedge = Wedge(
            (x, y),
            r=radius,
            theta1=start_deg - sweep,
            theta2=start_deg,
            facecolor=STATE_META[st]["color"],
            edgecolor="#111111",
            linewidth=0.8,
            zorder=8,
        )
        ax.add_patch(wedge)
        start_deg -= sweep


def plot_ml_asr_tree(
    tree, tip_states, marginals, q_hat, loglik, manifest_meta, out_dir,
    dpi=300, ingroup_label="Ingroup", outgroup_label="Outgroup"
):
    x_coords, y_coords, max_x = compute_tree_layout(tree)
    n_tips = len(tree.get_terminals())

    fig, ax = plt.subplots(figsize=(16.5, max(7.2, n_tips * 0.85)), dpi=dpi)
    ax.set_facecolor("white")
    ax.set_aspect("equal", adjustable="box")

    def map_state(nid):
        probs = marginals[nid]
        return STATES[int(np.argmax(probs))]

    def draw_node(clade):
        px = x_coords[clade]
        py = y_coords[clade]
        p_state = map_state(clade._node_id)

        if not clade.is_terminal():
            ys = [y_coords[ch] for ch in clade.clades]
            draw_striped_vertical_connector(ax, px, min(ys), max(ys), [p_state], total_width=0.06)

        for ch in clade.clades:
            cx = x_coords[ch]
            cy = y_coords[ch]
            c_state = map_state(ch._node_id)
            draw_striped_horizontal_branch(ax, px, cx, cy, [c_state], total_height=0.11)
            draw_node(ch)

        if not clade.is_terminal():
            draw_pie_at_node(ax, px, py, marginals[clade._node_id], radius=0.16)
            sh, ufboot = parse_support_values(clade)
            if clade is not tree.root and (sh is not None or ufboot is not None):
                sup_label = f"{sh:g}/{ufboot:g}" if (sh is not None and ufboot is not None) else f"{ufboot:g}"
                ax.text(
                    px + 0.22,
                    py,
                    sup_label,
                    ha="left",
                    va="center",
                    fontsize=8.4,
                    fontweight="bold",
                    color="#222222",
                    zorder=9,
                )

    draw_node(tree.root)
    draw_tips_and_brackets(
        ax, tree, x_coords, y_coords, max_x, tip_states, manifest_meta,
        ingroup_label=ingroup_label, outgroup_label=outgroup_label
    )

    legend_handles = [
        Patch(facecolor=STATE_META[st]["color"], edgecolor="#111111", linewidth=1.1, label=STATE_META[st]["label"])
        for st in STATES
    ]
    ax.legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(0.01, 0.02),
        frameon=True,
        facecolor="white",
        edgecolor="#222222",
        fontsize=9.2,
        title=f"Mk Model (q = {q_hat:.3f}, lnL = {loglik:.2f})",
        title_fontsize=9.4,
    )

    ax.set_title(
        "Ancestral State Reconstruction (Maximum Likelihood — Mk Model)",
        fontsize=13.5,
        fontweight="bold",
        pad=12,
        color="#111111",
    )
    ax.set_xlim(-0.35, max_x + 8.6)
    ax.set_ylim(-0.85, n_tips - 0.15)
    ax.axis("off")

    os.makedirs(out_dir, exist_ok=True)
    png_path = os.path.join(out_dir, "asr_ml_tree.png")
    svg_path = os.path.join(out_dir, "asr_ml_tree.svg")
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[ML ASR] Saved {png_path} and {svg_path}")


def write_asr_summary(out_dir, tree, mpr_sets, marginals, parsimony_steps, q_hat, loglik):
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, "asr_summary.tsv")
    with open(tsv_path, "w", encoding="utf-8") as f:
        f.write(
            "node_id\tis_terminal\tsupport\tmpr_parsimony_states\t"
            "ml_map_state\tP_ancestral_1CR\tP_duplicate_CR\tP_remnant_CR2\tP_triplicate_CR\ttips\n"
        )
        for clade in tree.find_clades(order="preorder"):
            nid = clade._node_id
            mpr_str = "|".join(mpr_sets[nid])
            probs = marginals[nid]
            map_st = STATES[int(np.argmax(probs))]
            sh, uf = parse_support_values(clade)
            sup_str = f"{sh}/{uf}" if (sh is not None and uf is not None) else ""
            tips_str = ";".join(t.name for t in clade.get_terminals())
            f.write(
                f"{nid}\t{clade.is_terminal()}\t{sup_str}\t{mpr_str}\t{map_st}\t"
                f"{probs[0]:.4f}\t{probs[1]:.4f}\t{probs[2]:.4f}\t{probs[3]:.4f}\t{tips_str}\n"
            )
    print(f"[Done] Saved {tsv_path} (MPR cost={parsimony_steps}, ML q_hat={q_hat:.4f}, lnL={loglik:.4f})")


def main():
    manifest_meta, outgroups = read_manifest(args.manifest)
    species_list = list(manifest_meta.keys())
    tip_states = infer_cr_states(species_list, args.gb_dir, cr2_remnant_threshold=args.cr2_remnant_threshold)
    tree = load_rooted_tree(args.tree, outgroups)

    mpr_sets, parsimony_steps = compute_mpr_parsimony(tree, tip_states, parsimony_mode=args.parsimony_mode)
    star_nodes = detect_duplication_events(tree, mpr_sets)
    q_hat, loglik, marginals = compute_ml_asr(tree, tip_states)

    plot_fitch_asr_tree(
        tree,
        tip_states,
        mpr_sets,
        star_nodes,
        manifest_meta,
        args.output_dir,
        low_support_thr=args.low_support_threshold,
        dpi=args.dpi,
        parsimony_mode=args.parsimony_mode,
        ingroup_label=args.ingroup_label,
        outgroup_label=args.outgroup_label,
    )
    plot_ml_asr_tree(
        tree,
        tip_states,
        marginals,
        q_hat,
        loglik,
        manifest_meta,
        args.output_dir,
        dpi=args.dpi,
        ingroup_label=args.ingroup_label,
        outgroup_label=args.outgroup_label,
    )
    write_asr_summary(args.output_dir, tree, mpr_sets, marginals, parsimony_steps, q_hat, loglik)


if __name__ == "__main__":
    main()
