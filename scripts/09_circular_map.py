import os
import re
import math
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Rectangle
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image, ImageDraw
from Bio import SeqIO


parser = argparse.ArgumentParser(
    description="Generates publication-grade circular mitogenome maps (Lima et al. / OGDRAW style) from GenBank (.gb) files"
)
parser.add_argument(
    "-i",
    "--input_dir",
    type=str,
    default="results/07_dloop",
    help="Directory containing annotated GenBank (.gb) files (default: results/07_dloop)",
)
parser.add_argument(
    "-o",
    "--output_dir",
    type=str,
    default="results/09_circular_maps",
    help="Output directory for circular map PNG and SVG files (default: results/09_circular_maps)",
)
parser.add_argument(
    "--images_dir",
    type=str,
    default="data/images",
    help="Optional directory with species portraits named <Species_name>.png/.jpg (default: data/images)",
)
parser.add_argument(
    "--dpi",
    type=int,
    default=300,
    help="Resolution in DPI for PNG outputs (default: 300)",
)
parser.add_argument(
    "--show_photo_guide",
    action="store_true",
    help="Draw a subtle dashed circle in the center when no portrait image is found",
)
parser.add_argument(
    "--photo_zoom",
    type=float,
    default=0.34,
    help="Scale factor for the center portrait image (default: 0.34)",
)
args = parser.parse_args()



CATEGORY_COLORS = {
    "rRNA": "#7F7F7F",
    "tRNA": "#C4C4C4",
    "NADH": "#731D8A",
    "COx": "#B8298E",
    "ATP_CytB": "#2B3990",
    "CR": "#F38A1F",
}

LEGEND_ITEMS = [
    ("rRNA genes", CATEGORY_COLORS["rRNA"]),
    ("tRNA genes", CATEGORY_COLORS["tRNA"]),
    ("NADH genes", CATEGORY_COLORS["NADH"]),
    ("COx genes", CATEGORY_COLORS["COx"]),
    ("ATP-s / CytB genes", CATEGORY_COLORS["ATP_CytB"]),
    ("Control regions", CATEGORY_COLORS["CR"]),
]

AA3_TO_AA1 = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C",
    "gln": "Q", "glu": "E", "gly": "G", "his": "H", "ile": "I",
    "leu": "L", "lys": "K", "met": "M", "phe": "F", "pro": "P",
    "ser": "S", "thr": "T", "trp": "W", "tyr": "Y", "val": "V",
}

CDS_MAP = {
    "nd1": ("NADH", "ND1"), "nad1": ("NADH", "ND1"),
    "nd2": ("NADH", "ND2"), "nad2": ("NADH", "ND2"),
    "nd3": ("NADH", "ND3"), "nad3": ("NADH", "ND3"),
    "nd4": ("NADH", "ND4"), "nad4": ("NADH", "ND4"),
    "nd4l": ("NADH", "ND4L"), "nad4l": ("NADH", "ND4L"),
    "nd5": ("NADH", "ND5"), "nad5": ("NADH", "ND5"),
    "nd6": ("NADH", "ND6"), "nad6": ("NADH", "ND6"),
    "cox1": ("COx", "COx1"), "co1": ("COx", "COx1"), "coi": ("COx", "COx1"),
    "cox2": ("COx", "COx2"), "co2": ("COx", "COx2"), "coii": ("COx", "COx2"),
    "cox3": ("COx", "COx3"), "co3": ("COx", "COx3"), "coiii": ("COx", "COx3"),
    "atp6": ("ATP_CytB", "ATP6"), "atpase6": ("ATP_CytB", "ATP6"),
    "atp8": ("ATP_CytB", "ATP8"), "atpase8": ("ATP_CytB", "ATP8"),
    "cytb": ("ATP_CytB", "CytB"), "cob": ("ATP_CytB", "CytB"), "cytochromeb": ("ATP_CytB", "CytB"),
}


def classify_and_label_feature(feature):
    ftype = feature.type
    genes = feature.qualifiers.get("gene", [])
    products = feature.qualifiers.get("product", [])
    notes = feature.qualifiers.get("note", [])
    raw = (genes[0] if genes else (products[0] if products else (notes[0] if notes else ""))).strip()
    low = raw.lower()
    prod_low = " ".join(products).lower()

    if ftype == "D-loop":
        label = (notes[0] if notes else (products[0] if products else "CR1")).strip()
        if not label.upper().startswith("CR"):
            label = "CR1"
        return "CR", label

    if ftype == "rRNA":
        if "rrns" in low or "12s" in low or "12s" in prod_low or "s-rrna" in low:
            return "rRNA", "rRNA 12S"
        if "rrnl" in low or "16s" in low or "16s" in prod_low or "l-rrna" in low:
            return "rRNA", "rRNA 16S"
        return "rRNA", raw or "rRNA"

    if ftype == "tRNA":
        for text in (low, prod_low):
            m_full = re.search(r"trna[-_]?([a-z]{3})(\d*)", text)
            if m_full and m_full.group(1) in AA3_TO_AA1:
                return "tRNA", f"tRNA-{AA3_TO_AA1[m_full.group(1)]}{m_full.group(2)}"
        m_short = re.match(r"trn([a-z])(\d*)", low)
        if m_short:
            return "tRNA", f"tRNA-{m_short.group(1).upper()}{m_short.group(2)}"
        return "tRNA", raw or "tRNA"

    if ftype == "CDS":
        norm = low.replace(" ", "")
        if norm in CDS_MAP:
            return CDS_MAP[norm]
        return "NADH", raw.upper()

    return None, None


def bp_to_angle_deg(bp_pos, genome_len):
    return 90.0 - (bp_pos / genome_len) * 360.0


def find_species_image(images_dir, species_name):
    if not images_dir or not os.path.isdir(images_dir):
        return None
    for ext in (".png", ".jpg", ".jpeg", ".webp"):
        candidate = os.path.join(images_dir, f"{species_name}{ext}")
        if os.path.isfile(candidate):
            return candidate
    return None


def make_circular_portrait(image_path, size_px=340):

    img = Image.open(image_path).convert("RGBA")
    alpha = img.getchannel("A")

    if alpha.getextrema()[0] < 250:
        bbox = alpha.point(lambda a: 255 if a > 15 else 0).getbbox()
        if bbox:
            img = img.crop(bbox)
        inner = int(size_px * 0.94)
        img.thumbnail((inner, inner), Image.LANCZOS)
        canvas = Image.new("RGBA", (size_px, size_px), (0, 0, 0, 0))
        x_off = (size_px - img.width) // 2
        y_off = (size_px - img.height) // 2
        canvas.paste(img, (x_off, y_off), img)
        return np.asarray(canvas)

    w, h = img.size
    side = min(w, h)
    left = (w - side) // 2
    top = (h - side) // 2
    img = img.crop((left, top, left + side, top + side)).resize((size_px, size_px), Image.LANCZOS)

    mask = Image.new("L", (size_px, size_px), 0)
    draw = ImageDraw.Draw(mask)
    draw.ellipse((0, 0, size_px - 1, size_px - 1), fill=255)
    img.putalpha(mask)
    return np.asarray(img)


def deoverlap_angles_clockwise(angles_cw, min_sep_deg=8.0, max_iter=1000):

    n = len(angles_cw)
    if n <= 1:
        return list(angles_cw)

    order = np.argsort(angles_cw)
    pts = np.array([angles_cw[i] for i in order], dtype=float)

    for _ in range(max_iter):
        moved = False
        for i in range(n):
            j = (i + 1) % n
            diff = (pts[j] - pts[i]) if j > i else (pts[j] + 360.0 - pts[i])
            if diff < min_sep_deg - 1e-6:
                shift = 0.5 * (min_sep_deg - diff)
                pts[i] -= shift
                pts[j] += shift
                moved = True
        if not moved:
            break

    pts = pts % 360.0
    result = [0.0] * n
    for idx_sorted, orig_idx in enumerate(order):
        result[orig_idx] = pts[idx_sorted]
    return result


def plot_circular_mitogenome(gb_path, output_dir, images_dir=None, dpi=300, show_photo_guide=False, photo_zoom=0.34):
    record = SeqIO.read(gb_path, "genbank")
    genome_len = len(record.seq)
    species_name = os.path.splitext(os.path.basename(gb_path))[0]
    species_display = species_name.replace("_", " ")

    features_data = []
    for feat in record.features:
        if feat.type not in ("CDS", "rRNA", "tRNA", "D-loop"):
            continue
        category, label = classify_and_label_feature(feat)
        if not category:
            continue
        start = int(feat.location.start)
        end = int(feat.location.end)
        strand = -1 if feat.location.strand == -1 else 1
        mid = 0.5 * (start + end)
        features_data.append({
            "start": start,
            "end": end,
            "mid": mid,
            "strand": strand,
            "category": category,
            "label": label,
            "color": CATEGORY_COLORS[category],
        })

    r_backbone = 0.62
    track_width = 0.046
    r_outer_in = r_backbone + 0.014
    r_outer_out = r_outer_in + track_width
    r_inner_out = r_backbone - 0.014
    r_trna_in = r_outer_out + 0.010
    r_trna_out = r_trna_in + 0.034

    fig, ax = plt.subplots(figsize=(10.5, 10.5), dpi=dpi)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.28, 1.28)
    ax.set_ylim(-1.28, 1.28)

    backbone = Circle((0, 0), r_backbone, fill=False, edgecolor="#111111", linewidth=2.2, zorder=3)
    ax.add_patch(backbone)

    max_kb = genome_len // 1000
    for kb in range(0, max_kb + 1):
        bp = kb * 1000
        ang_deg = bp_to_angle_deg(bp, genome_len)
        ang_rad = math.radians(ang_deg)
        is_major = (kb % 2 == 0)
        tick_len = 0.022 if is_major else 0.012
        r0 = r_backbone
        r1 = r_backbone - tick_len
        ax.plot(
            [r0 * math.cos(ang_rad), r1 * math.cos(ang_rad)],
            [r0 * math.sin(ang_rad), r1 * math.sin(ang_rad)],
            color="#111111",
            linewidth=1.2 if is_major else 0.8,
            zorder=4,
        )
        if is_major and kb > 0:
            r_txt = r_backbone - 0.072
            ax.text(
                r_txt * math.cos(ang_rad),
                r_txt * math.sin(ang_rad),
                f"{kb} kbp",
                ha="center",
                va="center",
                fontsize=8.6,
                color="#222222",
                zorder=5,
            )

    for fd in features_data:
        theta_start = bp_to_angle_deg(fd["start"], genome_len)
        theta_end = bp_to_angle_deg(fd["end"], genome_len)
        theta1, theta2 = min(theta_start, theta_end), max(theta_start, theta_end)
        if abs(theta2 - theta1) < 0.35:
            mid_ang = 0.5 * (theta1 + theta2)
            theta1, theta2 = mid_ang - 0.25, mid_ang + 0.25

        if fd["category"] == "tRNA":
            r_outer = r_trna_out
            w_track = 0.034
        else:
            r_outer = r_outer_out if fd["strand"] == 1 else r_inner_out
            w_track = track_width

        wedge = Wedge(
            center=(0, 0),
            r=r_outer,
            theta1=theta1,
            theta2=theta2,
            width=w_track,
            facecolor=fd["color"],
            edgecolor="white",
            linewidth=0.4,
            zorder=6,
        )
        ax.add_patch(wedge)

    raw_cw = [(fd["mid"] / genome_len) * 360.0 for fd in features_data]
    adj_cw = deoverlap_angles_clockwise(raw_cw, min_sep_deg=8.0, max_iter=1000)

    for fd, orig_cw, label_cw in zip(features_data, raw_cw, adj_cw):
        orig_rad = math.radians(90.0 - orig_cw)
        label_rad = math.radians(90.0 - label_cw)

        r_anchor = (r_trna_out + 0.008) if fd["category"] == "tRNA" else (r_outer_out + 0.008)
        r_elbow = r_trna_out + 0.055
        r_label = r_trna_out + 0.125

        x0, y0 = r_anchor * math.cos(orig_rad), r_anchor * math.sin(orig_rad)
        x1, y1 = r_elbow * math.cos(orig_rad), r_elbow * math.sin(orig_rad)
        x2, y2 = (r_label - 0.02) * math.cos(label_rad), (r_label - 0.02) * math.sin(label_rad)
        xt, yt = r_label * math.cos(label_rad), r_label * math.sin(label_rad)

        line_color = fd["color"] if fd["category"] != "tRNA" else "#A8A8A8"
        ax.plot([x0, x1, x2], [y0, y1, y2], color=line_color, linewidth=0.75, alpha=0.85, zorder=2)

        cos_a = math.cos(label_rad)
        if abs(cos_a) < 0.12:
            ha = "center"
        elif cos_a > 0:
            ha = "left"
        else:
            ha = "right"

        txt_color = fd["color"] if fd["category"] != "tRNA" else "#8C8C8C"
        font_weight = "bold" if fd["category"] != "tRNA" else "normal"
        font_size = 8.8 if fd["category"] != "tRNA" else 7.4

        ax.text(
            xt,
            yt,
            fd["label"],
            ha=ha,
            va="center",
            fontsize=font_size,
            fontweight=font_weight,
            color=txt_color,
            zorder=7,
        )

    img_path = find_species_image(images_dir, species_name)
    if img_path:
        portrait_arr = make_circular_portrait(img_path, size_px=340)
        imagebox = OffsetImage(portrait_arr, zoom=photo_zoom)
        ab = AnnotationBbox(imagebox, (0.0, 0.145), frameon=False, zorder=8)
        ax.add_artist(ab)
    elif show_photo_guide:
        guide = Circle((0.0, 0.145), 0.24, fill=False, edgecolor="#CCCCCC", linestyle="--", linewidth=1.0, zorder=2)
        ax.add_patch(guide)

    size_str = f"{genome_len:,} bp".replace(",", ".")
    ax.text(
        0.0,
        -0.19,
        rf"$\it{{{species_display.replace(' ', r'\ ')}}}$ mitochondrion",
        ha="center",
        va="center",
        fontsize=9.8,
        color="#111111",
        zorder=9,
    )
    ax.text(
        0.0,
        -0.265,
        size_str,
        ha="center",
        va="center",
        fontsize=11.0,
        fontweight="bold",
        color="#111111",
        zorder=9,
    )

    leg_x0, leg_y0 = 0.64, -1.23
    leg_w, leg_h = 0.60, 0.44
    leg_box = Rectangle(
        (leg_x0, leg_y0),
        leg_w,
        leg_h,
        facecolor="white",
        edgecolor="#111111",
        linewidth=1.8,
        zorder=10,
    )
    ax.add_patch(leg_box)

    ax.text(
        leg_x0 + leg_w * 0.5,
        leg_y0 + leg_h,
        " Legend ",
        ha="center",
        va="center",
        fontsize=11.5,
        fontstyle="italic",
        color="#111111",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
        zorder=11,
    )

    y_step = 0.062
    y_start = leg_y0 + leg_h - 0.068
    for idx, (lbl, col) in enumerate(LEGEND_ITEMS):
        yi = y_start - idx * y_step
        swatch = Rectangle(
            (leg_x0 + 0.035, yi - 0.015),
            0.034,
            0.030,
            facecolor=col,
            edgecolor="none",
            zorder=11,
        )
        ax.add_patch(swatch)
        ax.text(
            leg_x0 + 0.090,
            yi,
            lbl,
            ha="left",
            va="center",
            fontsize=9.8,
            fontweight="bold",
            color="#222222",
            zorder=11,
        )

    os.makedirs(output_dir, exist_ok=True)
    png_path = os.path.join(output_dir, f"{species_name}_circular_map.png")
    svg_path = os.path.join(output_dir, f"{species_name}_circular_map.svg")
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Map] Saved {png_path} and {svg_path}")


def main():
    os.makedirs(args.output_dir, exist_ok=True)
    os.makedirs(args.images_dir, exist_ok=True)

    gb_files = sorted(
        os.path.join(args.input_dir, f)
        for f in os.listdir(args.input_dir)
        if f.endswith(".gb")
    )
    if not gb_files:
        raise FileNotFoundError(f"No .gb files found in {args.input_dir}")

    print(f"[Init] Found {len(gb_files)} GenBank files in {args.input_dir}")
    for gb_path in gb_files:
        plot_circular_mitogenome(
            gb_path,
            args.output_dir,
            images_dir=args.images_dir,
            dpi=args.dpi,
            show_photo_guide=args.show_photo_guide,
            photo_zoom=args.photo_zoom,
        )
    print(f"[Done] All circular maps saved to {args.output_dir}")


if __name__ == "__main__":
    main()
