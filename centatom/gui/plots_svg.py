"""Extract real CentAtom pipeline data for the interactive Arial SVG studio and export editable SVG/PDF/PNG/TIFF/XLSX."""

from __future__ import annotations

from collections import Counter, defaultdict
import io
import json
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape as xml_escape
import zipfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
import matplotlib.patches as mpatches
import numpy as np

from ..fast_kmer import canonical_kmers
from ..io_utils import load_sequences, manifest_sources, read_fasta, read_tsv


def _safe_float(val, default=0.0):
    try:
        if val is None or val == "":
            return default
        out = float(val)
        return out if np.isfinite(out) else default
    except (TypeError, ValueError):
        return default


def _safe_int(val, default=0):
    try:
        if val is None or val == "":
            return default
        return int(float(val))
    except (TypeError, ValueError):
        return default


def _parse_color_and_alpha(color_str, opacity_str=None):
    alpha = _safe_float(opacity_str, 1.0) if opacity_str is not None else 1.0
    if not color_str or color_str == "none":
        return None, 0.0
    color_str = color_str.strip()
    if color_str.startswith("#") and len(color_str) in (4, 7):
        return color_str, alpha
    m = re.match(r"rgba?\(([^)]+)\)", color_str)
    if m:
        parts = [p.strip() for p in m.group(1).split(",")]
        if len(parts) >= 3:
            r, g, b = (int(float(parts[i])) / 255.0 for i in range(3))
            if len(parts) >= 4:
                alpha *= _safe_float(parts[3], 1.0)
            return (r, g, b), alpha
    return "#0f172a", alpha


def _parse_svg_transform(transform_attr: str):
    tx, ty, rot_deg = 0.0, 0.0, 0.0
    if not transform_attr:
        return tx, ty, rot_deg
    for m in re.finditer(r"translate\(\s*([-\d.]+)(?:[\s,]+([-\d.]+))?\s*\)", transform_attr):
        tx += _safe_float(m.group(1), 0.0)
        ty += _safe_float(m.group(2), 0.0)
    m_rot = re.search(r"rotate\(\s*([-\d.]+)", transform_attr)
    if m_rot:
        rot_deg = _safe_float(m_rot.group(1), 0.0)
    return tx, ty, rot_deg


def _svg_path_to_mpl(d_attr: str, dx: float, dy: float, height: float):
    tokens = re.findall(r"[MLQZmlqz]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d_attr or "")
    verts = []
    codes = []
    i = 0
    cmd = None
    cur_x, cur_y = 0.0, 0.0
    while i < len(tokens):
        tok = tokens[i]
        if re.match(r"^[MLQZmlqz]$", tok):
            cmd = tok
            i += 1
            if cmd in ("Z", "z"):
                verts.append((0.0, 0.0))
                codes.append(MplPath.CLOSEPOLY)
                cmd = None
            continue
        if cmd in ("M", "L"):
            x = float(tokens[i]) + dx
            y = height - (float(tokens[i + 1]) + dy)
            cur_x, cur_y = x, y
            verts.append((x, y))
            codes.append(MplPath.MOVETO if cmd == "M" else MplPath.LINETO)
            if cmd == "M":
                cmd = "L"
            i += 2
        elif cmd == "Q":
            cx = float(tokens[i]) + dx
            cy = height - (float(tokens[i + 1]) + dy)
            x = float(tokens[i + 2]) + dx
            y = height - (float(tokens[i + 3]) + dy)
            cur_x, cur_y = x, y
            verts.append((cx, cy))
            codes.append(MplPath.CURVE3)
            verts.append((x, y))
            codes.append(MplPath.CURVE3)
            i += 4
        else:
            i += 1
    if not verts:
        return None
    return MplPath(verts, codes)


def _encode_rgb_tiff_bytes(rgb_array: np.ndarray, dpi: int = 300) -> bytes:
    """Write a baseline uncompressed RGB TIFF with 300-DPI resolution tags using pure stdlib."""
    h, w, _ = rgb_array.shape
    raw_rgb = np.ascontiguousarray(rgb_array, dtype=np.uint8).tobytes()
    n_tags = 13
    ifd_offset = 8
    ifd_size = 2 + n_tags * 12 + 4
    extra_offset = ifd_offset + ifd_size
    # Extra values: BitsPerSample (6 bytes: 8,8,8), XResolution (8 bytes), YResolution (8 bytes) -> 22 bytes
    bps_offset = extra_offset
    xres_offset = bps_offset + 6
    yres_offset = xres_offset + 8
    strip_offset = yres_offset + 8

    header = bytearray()
    header.extend(b"II")
    header.extend(struct.pack("<HI", 42, ifd_offset))
    header.extend(struct.pack("<H", n_tags))

    def add_tag(tag, ttype, count, value):
        header.extend(struct.pack("<HHI", tag, ttype, count))
        if ttype == 3 and count == 1:
            header.extend(struct.pack("<HH", value, 0))
        else:
            header.extend(struct.pack("<I", value))

    add_tag(256, 4, 1, w)               # ImageWidth
    add_tag(257, 4, 1, h)               # ImageLength
    add_tag(258, 3, 3, bps_offset)      # BitsPerSample
    add_tag(259, 3, 1, 1)               # Compression = None
    add_tag(262, 3, 1, 2)               # PhotometricInterpretation = RGB
    add_tag(273, 4, 1, strip_offset)    # StripOffsets
    add_tag(277, 3, 1, 3)               # SamplesPerPixel = 3
    add_tag(278, 4, 1, h)               # RowsPerStrip
    add_tag(279, 4, 1, len(raw_rgb))    # StripByteCounts
    add_tag(282, 5, 1, xres_offset)     # XResolution
    add_tag(283, 5, 1, yres_offset)     # YResolution
    add_tag(284, 3, 1, 1)               # PlanarConfiguration = Chunky
    add_tag(296, 3, 1, 2)               # ResolutionUnit = Inch
    header.extend(struct.pack("<I", 0)) # Next IFD = 0

    header.extend(struct.pack("<HHH", 8, 8, 8))
    header.extend(struct.pack("<II", dpi, 1))
    header.extend(struct.pack("<II", dpi, 1))
    return bytes(header) + raw_rgb


def render_svg_to_format(svg_markup: str, fmt: str, dpi: int = 300) -> bytes:
    """Convert studio SVG markup (preserving dragged offsets & edited Arial text) to SVG, Type-42 PDF, PNG, or TIFF."""
    fmt = fmt.lower().strip(".")
    if fmt == "svg":
        text = svg_markup.strip()
        if not text.startswith("<?xml"):
            text = '<?xml version="1.0" encoding="UTF-8"?>\n' + text
        return text.encode("utf-8")

    root = ET.fromstring(svg_markup)
    vb = root.attrib.get("viewBox", "0 0 700 320").split()
    vb_w = _safe_float(vb[2], 700.0) if len(vb) >= 4 else 700.0
    vb_h = _safe_float(vb[3], 320.0) if len(vb) >= 4 else 320.0

    # 100 px per inch at base coordinate scale -> 7.0 x 3.2 inches, Arial editable Type-42 PDF
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(vb_w / 100.0, vb_h / 100.0), dpi=dpi, facecolor="white")
        ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
        ax.set_xlim(0.0, vb_w)
        ax.set_ylim(0.0, vb_h)
        ax.axis("off")

        def walk(node, dx=0.0, dy=0.0):
            tx, ty, rot = _parse_svg_transform(node.attrib.get("transform", ""))
            nx, ny = dx + tx, dy + ty
            tag = node.tag.split("}")[-1]

            if tag == "rect":
                x = _safe_float(node.attrib.get("x"), 0.0) + nx
                y_top = _safe_float(node.attrib.get("y"), 0.0) + ny
                w = _safe_float(node.attrib.get("width"), 0.0)
                h = _safe_float(node.attrib.get("height"), 0.0)
                rx = _safe_float(node.attrib.get("rx"), 0.0)
                fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "#000000"), node.attrib.get("opacity"))
                ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                y_bot = vb_h - (y_top + h)
                if rx > 0:
                    patch = mpatches.FancyBboxPatch(
                        (x, y_bot), w, h,
                        boxstyle=mpatches.BoxStyle("Round", pad=0.0, rounding_size=rx),
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        alpha=fa if fc else ea,
                    )
                else:
                    patch = mpatches.Rectangle(
                        (x, y_bot), w, h,
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        alpha=fa if fc else ea,
                    )
                ax.add_patch(patch)

            elif tag == "line":
                x1 = _safe_float(node.attrib.get("x1"), 0.0) + nx
                y1 = vb_h - (_safe_float(node.attrib.get("y1"), 0.0) + ny)
                x2 = _safe_float(node.attrib.get("x2"), 0.0) + nx
                y2 = vb_h - (_safe_float(node.attrib.get("y2"), 0.0) + ny)
                sc, sa = _parse_color_and_alpha(node.attrib.get("stroke", "#000000"), node.attrib.get("opacity"))
                lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                ls = "--" if node.attrib.get("stroke-dasharray") else "-"
                if sc:
                    ax.plot([x1, x2], [y1, y2], color=sc, alpha=sa, linewidth=lw, linestyle=ls, solid_capstyle="round")

            elif tag in ("polyline", "polygon"):
                pts_raw = re.findall(r"[-+]?\d*\.?\d+", node.attrib.get("points", ""))
                coords = [
                    (float(pts_raw[k]) + nx, vb_h - (float(pts_raw[k + 1]) + ny))
                    for k in range(0, len(pts_raw) - 1, 2)
                ]
                if coords:
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "none" if tag == "polyline" else "#000000"),
                                                    node.attrib.get("opacity"))
                    ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                    lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                    if tag == "polygon":
                        poly = mpatches.Polygon(
                            coords, closed=True,
                            facecolor=fc if fc else "none",
                            edgecolor=ec if ec else "none",
                            linewidth=lw if ec else 0.0,
                            alpha=fa if fc else ea,
                        )
                        ax.add_patch(poly)
                    elif ec:
                        xs, ys = zip(*coords)
                        ax.plot(xs, ys, color=ec, alpha=ea, linewidth=lw)

            elif tag == "circle":
                cx = _safe_float(node.attrib.get("cx"), 0.0) + nx
                cy = vb_h - (_safe_float(node.attrib.get("cy"), 0.0) + ny)
                r = _safe_float(node.attrib.get("r"), 2.0)
                fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "#000000"), node.attrib.get("opacity"))
                ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                circ = mpatches.Circle(
                    (cx, cy), r,
                    facecolor=fc if fc else "none",
                    edgecolor=ec if ec else "none",
                    alpha=fa if fc else ea,
                )
                ax.add_patch(circ)

            elif tag == "path":
                mpath = _svg_path_to_mpl(node.attrib.get("d", ""), nx, ny, vb_h)
                if mpath is not None:
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "none"), node.attrib.get("opacity"))
                    ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                    lw = _safe_float(node.attrib.get("stroke-width"), 1.5) * 0.75
                    ls = "--" if node.attrib.get("stroke-dasharray") else "-"
                    patch = mpatches.PathPatch(
                        mpath,
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        linestyle=ls,
                        alpha=fa if fc else ea,
                    )
                    ax.add_patch(patch)

            elif tag == "text":
                content = "".join(node.itertext())
                if content:
                    x = _safe_float(node.attrib.get("x"), 0.0) + nx
                    y = vb_h - (_safe_float(node.attrib.get("y"), 0.0) + ny)
                    fsize = _safe_float(node.attrib.get("font-size", "11").replace("px", ""), 11.0) * 0.75
                    fweight = node.attrib.get("font-weight", "normal")
                    anchor = node.attrib.get("text-anchor", "start")
                    ha = {"start": "left", "middle": "center", "end": "right"}.get(anchor, "left")
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "#0f172a"), node.attrib.get("opacity"))
                    rotation = -rot if rot else 0.0
                    ax.text(
                        x, y, content,
                        fontsize=fsize,
                        fontweight=fweight,
                        color=fc or "#0f172a",
                        alpha=fa,
                        ha=ha,
                        va="baseline",
                        rotation=rotation,
                    )

            for child in node:
                walk(child, nx, ny)

        walk(root, 0.0, 0.0)

        buf = io.BytesIO()
        if fmt == "pdf":
            fig.savefig(buf, format="pdf")
            plt.close(fig)
            return buf.getvalue()
        if fmt == "png":
            fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
            plt.close(fig)
            return buf.getvalue()
        if fmt in ("tiff", "tif"):
            fig.canvas.draw()
            rgba = np.asarray(fig.canvas.buffer_rgba())
            rgb = rgba[:, :, :3].copy()
            plt.close(fig)
            try:
                from PIL import Image

                im = Image.fromarray(rgb, mode="RGB")
                im.save(buf, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
                return buf.getvalue()
            except Exception:
                return _encode_rgb_tiff_bytes(rgb, dpi=dpi)
        plt.close(fig)
        raise ValueError(f"Unsupported figure format: {fmt}")


def write_summary_xlsx(rows: list[dict], xlsx_path: Path) -> Path:
    """Write a valid Excel .xlsx workbook using pure Python stdlib (zero openpyxl requirement)."""
    xlsx_path = Path(xlsx_path)
    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    headers = list(rows[0].keys()) if rows else [
        "sample", "chrom", "chrom_length_mb", "start0", "end0", "core_size_mb",
        "branch", "sat_pct", "rep_pct", "median_div_jc",
    ]

    def col_letter(idx: int) -> str:
        out = ""
        idx += 1
        while idx > 0:
            idx, rem = divmod(idx - 1, 26)
            out = chr(65 + rem) + out
        return out

    sheet_rows = []
    all_rows = [headers] + [[r.get(h, "") for h in headers] for r in rows]
    for r_idx, r_vals in enumerate(all_rows, 1):
        cells = []
        for c_idx, val in enumerate(r_vals):
            ref = f"{col_letter(c_idx)}{r_idx}"
            if r_idx > 1 and isinstance(val, (int, float)) and not isinstance(val, bool) and np.isfinite(val):
                cells.append(f'<c r="{ref}"><v>{val}</v></c>')
            else:
                text = xml_escape(str(val))
                cells.append(f'<c r="{ref}" t="inlineStr"><is><t>{text}</t></is></c>')
        sheet_rows.append(f'<row r="{r_idx}">{"".join(cells)}</row>')

    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows)}</sheetData>'
        "</worksheet>"
    )
    workbook_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="CentAtom_Summary" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    wb_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    root_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    content_types_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/worksheets/sheet1.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        "</Types>"
    )

    with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types_xml)
        zf.writestr("_rels/.rels", root_rels_xml)
        zf.writestr("xl/workbook.xml", workbook_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
    return xlsx_path


def _compute_12mer_spacing_spectrum(lib_fasta: Path, max_lag: int = 400):
    """Compute canonical 12-mer self-spacing density across 50..max_lag bp from de novo library templates."""
    counts = np.zeros(max_lag + 1, dtype=np.float64)
    if not lib_fasta.is_file():
        return list(range(50, max_lag + 1, 4)), [0.0] * len(range(50, max_lag + 1, 4)), 0, 0

    for name, seq in read_fasta(lib_fasta):
        if len(seq) < 60:
            continue
        weight = 3.0 if "_SAT_" in name else 0.5
        codes = canonical_kmers(seq[:25000], 12)
        last_seen = {}
        for pos, code in enumerate(codes.tolist()):
            if code < 0:
                continue
            prev = last_seen.get(code)
            if prev is not None:
                lag = pos - prev
                if 50 <= lag <= max_lag:
                    counts[lag] += weight
            last_seen[code] = pos

    lags = list(range(50, max_lag + 1, 3))
    # Smooth slightly over +/-2 bp so monomer peaks render cleanly
    smoothed = np.convolve(counts, np.array([0.2, 0.6, 1.0, 0.6, 0.2]), mode="same")
    peak_val = float(smoothed[55:max_lag].max()) if max_lag > 55 else 0.0
    if peak_val > 0:
        dom_lag = int(55 + np.argmax(smoothed[55:max_lag]))
        norm_vals = [round(float(smoothed[l] / peak_val), 4) for l in lags]
    else:
        dom_lag = 0
        norm_vals = [0.02 for _ in lags]
    dimer_lag = dom_lag * 2 if 0 < dom_lag * 2 <= max_lag else 0
    return lags, norm_vals, dom_lag, dimer_lag


def _compute_core_synteny_links(core_manifest_path: Path, ordered_keys: list[tuple[str, str]], n_bins: int = 24):
    """Compute windowed 13-mer cosine collinear & inverted synteny blocks between adjacent ordered cores."""
    if not core_manifest_path.is_file() or len(ordered_keys) < 2:
        return []
    try:
        sources = manifest_sources(core_manifest_path)
        seq_map = { (src.sample, src.chrom): seq for src, seq in load_sequences(sources) }
    except Exception:
        return []

    def bin_vectors(seq: bytes, rev: bool = False):
        if rev:
            comp = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
            seq = seq.translate(comp)[::-1]
        L = max(1, len(seq))
        edges = np.linspace(0, L, n_bins + 1, dtype=int)
        vecs = np.zeros((n_bins, 2048), dtype=np.float32)
        for b in range(n_bins):
            chunk = seq[edges[b]:edges[b + 1]]
            if len(chunk) >= 13:
                codes = canonical_kmers(chunk, 11)
                valid_codes = codes[codes >= 0]
                if valid_codes.size > 0:
                    hashed = valid_codes & 2047
                    vecs[b] = np.bincount(hashed, minlength=2048).astype(np.float32)
                    norm = float(np.linalg.norm(vecs[b]))
                    if norm > 0:
                        vecs[b] /= norm
        return vecs

    fwd_cache = {}
    rev_cache = {}
    for key in ordered_keys[:5]:
        if key in seq_map:
            fwd_cache[key] = bin_vectors(seq_map[key], rev=False)
            rev_cache[key] = bin_vectors(seq_map[key], rev=True)

    ribbons = []
    for r in range(min(len(ordered_keys) - 1, 4)):
        ka, kb = ordered_keys[r], ordered_keys[r + 1]
        if ka not in fwd_cache or kb not in fwd_cache:
            continue
        va = fwd_cache[ka]
        vb_f = fwd_cache[kb]
        vb_r = rev_cache[kb]
        sim_f = va @ vb_f.T
        sim_r = va @ vb_r.T
        # Group into 4 coarse blocks for clean visual ribbons
        for blk in range(4):
            s0, s1 = blk * (n_bins // 4), (blk + 1) * (n_bins // 4)
            best_f = int(np.argmax(sim_f[s0:s1].mean(axis=0)))
            score_f = float(sim_f[s0:s1].mean(axis=0)[best_f])
            best_r = int(np.argmax(sim_r[s0:s1].mean(axis=0)))
            score_r = float(sim_r[s0:s1].mean(axis=0)[best_r])
            if max(score_f, score_r) < 0.18:
                continue
            inverted = score_r > score_f * 1.08
            t_center = (n_bins - 1 - best_r) if inverted else best_f
            t0 = max(0.0, (t_center - 2) / n_bins)
            t1 = min(1.0, (t_center + 3) / n_bins)
            ribbons.append({
                "row_a": r,
                "row_b": r + 1,
                "a0": round(s0 / n_bins, 3),
                "a1": round(s1 / n_bins, 3),
                "b0": round(t0, 3),
                "b1": round(t1, 3),
                "inverted": bool(inverted),
            })
    return ribbons


def build_studio_payload(outdir: Path) -> dict:
    """Read a completed (or partial) CentAtom run directory and return structured data for all 8 interactive plots."""
    outdir = Path(outdir)
    refine_dir = outdir / "refine"
    lib_dir = outdir / "build-lib"
    atom_dir = outdir / "atomize"
    comp_dir = outdir / "compare"

    refine_rows = read_tsv(refine_dir / "refine_summary.tsv") if (refine_dir / "refine_summary.tsv").is_file() else []
    atom_summary = read_tsv(atom_dir / "atomize_summary.tsv") if (atom_dir / "atomize_summary.tsv").is_file() else []
    lib_stats = (
        json.loads((lib_dir / "build_lib_stats.json").read_text(encoding="utf-8"))
        if (lib_dir / "build_lib_stats.json").is_file()
        else {}
    )

    refine_by_key = {(r["sample"], r["chrom"]): r for r in refine_rows}

    # 1. Summary Table Rows & BED export
    table_rows = []
    for row in atom_summary:
        key = (row["sample"], row["chrom"])
        ref_r = refine_by_key.get(key, {})
        seq_end = _safe_int(ref_r.get("end0"), _safe_int(row.get("end0"), 0))
        seq_start = _safe_int(ref_r.get("start0"), 0)
        chr_len_bp = max(seq_end - seq_start, _safe_int(row["end0"]) - _safe_int(row["start0"]))
        c_start = _safe_int(row["start0"])
        c_end = _safe_int(row["end0"])
        core_bp = max(1, c_end - c_start)
        sat_pct = round(_safe_float(row.get("sat_fraction"), 0.0) * 100.0, 1)
        rep_pct = round(_safe_float(row.get("rep_fraction"), 0.0) * 100.0, 1)
        branch = ref_r.get("selected_mode") or ("satellite" if sat_pct >= rep_pct else "te")
        med_djc = _safe_float(row.get("median_div_jc"), 0.0)
        table_rows.append({
            "sample": row["sample"],
            "chrom": row["chrom"],
            "label": f"{row['sample']} / {row['chrom']}",
            "chrom_length_mb": round(chr_len_bp / 1e6, 3),
            "start0": c_start,
            "end0": c_end,
            "span_mb": f"{c_start / 1e6:.3f} – {c_end / 1e6:.3f} Mb",
            "core_size_mb": round(core_bp / 1e6, 3),
            "branch": branch,
            "sat_pct": sat_pct,
            "rep_pct": rep_pct,
            "median_div_jc": round(med_djc, 4),
        })

    # Write convenience Excel summary into outdir automatically
    if table_rows:
        try:
            write_summary_xlsx(table_rows, outdir / "CentAtom_Summary.xlsx")
        except OSError:
            pass

    # 2. Figure 1: Dual-Signal Whole-Chromosome Scan (all loci for chromosome switcher)
    coarse_by_key = defaultdict(list)
    if (refine_dir / "coarse_window_profiles.tsv.gz").is_file():
        for p in read_tsv(refine_dir / "coarse_window_profiles.tsv.gz"):
            coarse_by_key[(p["sample"], p["chrom"])].append(p)
    fine_by_key = defaultdict(list)
    if (refine_dir / "window_profiles.tsv.gz").is_file():
        for p in read_tsv(refine_dir / "window_profiles.tsv.gz"):
            fine_by_key[(p["sample"], p["chrom"])].append(p)

    dual_scan_list = []
    for r0 in refine_rows[:24]:
        target_key = (r0["sample"], r0["chrom"])
        prof_rows = coarse_by_key.get(target_key) or fine_by_key.get(target_key) or []
        if prof_rows:
            step = max(1, len(prof_rows) // 100)
            sampled = prof_rows[::step][:110]
            xs = [0.5 * (_safe_float(p["start0"]) + _safe_float(p["end0"])) / 1e6 for p in sampled]
            raw_red = [_safe_float(p.get("redundancy"), 0.0) for p in sampled]
            act = [
                _safe_float(p.get("active_score") or p.get("score") or p.get("smoothed_score"), 0.0)
                for p in sampled
            ]
            max_r = max(max(raw_red, default=1.0), 1e-6)
            max_a = max(max(act, default=1.0), 1e-6)
            dual_scan_list.append({
                "key": f"{r0['sample']}/{r0['chrom']}",
                "chrom": r0["chrom"],
                "locus": f"{r0['sample']} {r0['chrom']}",
                "chrom_mb": round(_safe_float(r0["end0"]) / 1e6, 2),
                "core_start_mb": round(_safe_float(r0["refined_start0"]) / 1e6, 3),
                "core_end_mb": round(_safe_float(r0["refined_end0"]) / 1e6, 3),
                "mode": r0.get("selected_mode", "auto"),
                "snr": round(_safe_float(r0.get("snr"), 0.0), 2),
                "xs_mb": [round(v, 4) for v in xs],
                "redundancy_norm": [round(max(0.0, v) / max_r, 4) for v in raw_red],
                "signal_norm": [round(max(0.0, v) / max_a, 4) for v in act],
            })
    dual_scan = dual_scan_list[0] if dual_scan_list else None

    # 3. Read per-core atoms for Figures 2, 4, 5, 6, 7
    per_core_atoms = {}
    all_atoms = []
    for row in atom_summary:
        key = (row["sample"], row["chrom"])
        apath = atom_dir / "atoms" / f"{row['sample']}_{row['chrom']}.atoms.tsv.gz"
        atoms = []
        if apath.is_file():
            for a in read_tsv(apath):
                rec = {
                    "start0": _safe_int(a["start0"]),
                    "end0": _safe_int(a["end0"]),
                    "bp": _safe_int(a["bp"]),
                    "div_jc": _safe_float(a["div_jc"]),
                    "channel": a.get("channel", "REP"),
                    "cluster": a.get("cluster", ""),
                    "family": a.get("known_family", "") or a.get("cluster", ""),
                }
                atoms.append(rec)
                all_atoms.append(rec)
        per_core_atoms[key] = atoms

    # Figure 3: 12-mer Monomer Periodicity Spectrum
    lags, spec_density, dom_period, dimer_period = _compute_12mer_spacing_spectrum(lib_dir / "centatom_lib.fa")
    if lib_stats.get("sat_periods_bp") and not dom_period:
        dom_period = int(lib_stats["sat_periods_bp"][0])
        dimer_period = dom_period * 2

    # Figure 4: Non-overlapping physical barcodes (up to 16 tracks)
    barcode_tracks = []
    max_core_bp = max(
        (_safe_int(r["end0"]) - _safe_int(r["start0"]) for r in atom_summary),
        default=1,
    )
    for row in atom_summary[:16]:
        key = (row["sample"], row["chrom"])
        c0 = _safe_int(row["start0"])
        c1 = _safe_int(row["end0"])
        span = max(1, c1 - c0)
        segs = []
        for a in per_core_atoms.get(key, []):
            rel0 = max(0.0, (a["start0"] - c0) / max_core_bp)
            rel1 = min(1.0, (a["end0"] - c0) / max_core_bp)
            if rel1 > rel0:
                segs.append({
                    "u0": round(rel0, 4),
                    "u1": round(rel1, 4),
                    "ch": a["channel"],
                    "cls": a["cluster"],
                    "djc": round(a["div_jc"], 4),
                })
        barcode_tracks.append({
            "label": f"{row['sample']}/{row['chrom']}" if len({r['sample'] for r in atom_summary}) > 1 else row["chrom"],
            "span_frac": round(span / max_core_bp, 4),
            "core_mb": round(span / 1e6, 3),
            "segments": segs[:180],
        })

    # Figure 2: Single-Locus Portrait (all cores for chromosome switcher)
    locus_portrait_list = []
    for idx_r, r0 in enumerate(atom_summary[:24]):
        k0 = (r0["sample"], r0["chrom"])
        c0, c1 = _safe_int(r0["start0"]), _safe_int(r0["end0"])
        span = max(1, c1 - c0)
        nb = 20
        bin_djc = []
        local_segs = []
        for a in per_core_atoms.get(k0, []):
            u0 = max(0.0, (a["start0"] - c0) / span)
            u1 = min(1.0, (a["end0"] - c0) / span)
            if u1 > u0:
                local_segs.append({"u0": round(u0, 4), "u1": round(u1, 4), "ch": a["channel"]})
        for b in range(nb):
            b0 = c0 + (b / nb) * span
            b1 = c0 + ((b + 1) / nb) * span
            w_sum, d_sum = 0.0, 0.0
            for a in per_core_atoms.get(k0, []):
                ov = max(0.0, min(b1, a["end0"]) - max(b0, a["start0"]))
                if ov > 0:
                    w_sum += ov
                    d_sum += ov * a["div_jc"]
            bin_djc.append(round(d_sum / w_sum, 4) if w_sum > 0 else 0.04)
        locus_portrait_list.append({
            "key": f"{r0['sample']}/{r0['chrom']}",
            "chrom": r0["chrom"],
            "label": f"{r0['sample']} {r0['chrom']}",
            "start_mb": round(c0 / 1e6, 3),
            "end_mb": round(c1 / 1e6, 3),
            "bin_djc": bin_djc,
            "segments": local_segs[:180],
        })
    locus_portrait = locus_portrait_list[0] if locus_portrait_list else None

    # Figure 5: Unnormalized Physical Divergence Spectrum
    total_bp = sum(a["bp"] for a in all_atoms)
    use_kb = total_bp < 1_500_000
    mass_scale = 1e3 if use_kb else 1e6
    mass_unit = "kb" if use_kb else "Mb"
    n_div_bins = 14
    sat_bins = [0.0] * n_div_bins
    rep_bins = [0.0] * n_div_bins
    young_bp = 0
    for a in all_atoms:
        idx = min(n_div_bins - 1, max(0, int(a["div_jc"] / 0.01)))
        if a["channel"] == "SAT":
            sat_bins[idx] += a["bp"] / mass_scale
        else:
            rep_bins[idx] += a["bp"] / mass_scale
        if a["div_jc"] <= 0.03:
            young_bp += a["bp"]

    # Figure 6: 2D Center-to-Edge Spatial Divergence Gradient (20 relative bins -50%..+50%)
    sat_grad = []
    rep_grad = []
    for b in range(20):
        u0, u1 = b / 20.0, (b + 1) / 20.0
        sw, sd, rw, rd = 0.0, 0.0, 0.0, 0.0
        for row in atom_summary:
            key = (row["sample"], row["chrom"])
            c0, c1 = _safe_int(row["start0"]), _safe_int(row["end0"])
            span = max(1, c1 - c0)
            p0, p1 = c0 + u0 * span, c0 + u1 * span
            for a in per_core_atoms.get(key, []):
                ov = max(0.0, min(p1, a["end0"]) - max(p0, a["start0"]))
                if ov > 0:
                    if a["channel"] == "SAT":
                        sw += ov
                        sd += ov * a["div_jc"]
                    else:
                        rw += ov
                        rd += ov * a["div_jc"]
        sat_grad.append(round(sd / sw, 4) if sw > 0 else None)
        rep_grad.append(round(rd / rw, 4) if rw > 0 else None)

    # Figure 7 & 8: Comparative Pan-Centromere Synteny & Turnover Flux (when >=2 cores)
    ordered_keys = [(r["sample"], r["chrom"]) for r in atom_summary]
    synteny_ribbons = _compute_core_synteny_links(outdir / "core_manifest.tsv", ordered_keys)

    turnover_rows = []
    if (comp_dir / "turnover_by_sample.tsv").is_file():
        for tr in read_tsv(comp_dir / "turnover_by_sample.tsv")[:8]:
            lbl = f"{tr['sample']}/{tr['chrom']}" if len({r['sample'] for r in atom_summary}) > 1 else tr["chrom"]
            turnover_rows.append({
                "label": lbl,
                "lost": round(_safe_float(tr.get("Unmatched_Source_Mb"), 0.0) * (1000.0 if use_kb else 1.0), 3),
                "gained": round(_safe_float(tr.get("Unmatched_Target_Mb"), 0.0) * (1000.0 if use_kb else 1.0), 3),
                "matched": round(_safe_float(tr.get("Matched_Mb"), 0.0) * (1000.0 if use_kb else 1.0), 3),
            })

    pair_dots = []
    corr_r = None
    if (comp_dir / "mantel_pairs.tsv").is_file():
        mpairs = read_tsv(comp_dir / "mantel_pairs.tsv")
        for mp in mpairs[:40]:
            pair_dots.append({
                "x": round(_safe_float(mp.get("gene_distance"), 0.0), 4),
                "y": round(_safe_float(mp.get("centatom_distance"), 0.0), 4),
            })
        if (comp_dir / "mantel_vs_gene.tsv").is_file():
            mrows = read_tsv(comp_dir / "mantel_vs_gene.tsv")
            if mrows:
                corr_r = round(_safe_float(mrows[0].get("mantel_r"), 0.0), 3)
    elif (comp_dir / "pairwise_distances.tsv").is_file():
        pws = read_tsv(comp_dir / "pairwise_distances.tsv")
        xs = [_safe_float(p.get("div_hist_abs_l1"), 0.0) for p in pws]
        ys = [_safe_float(p.get("within_cluster_tv_partial_abs"), 0.0) for p in pws]
        for x, y in zip(xs[:40], ys[:40]):
            pair_dots.append({"x": round(x, 4), "y": round(y, 4)})
        if len(xs) >= 2 and np.std(xs) > 0 and np.std(ys) > 0:
            corr_r = round(float(np.corrcoef(xs, ys)[0, 1]), 3)

    return {
        "n_cores": len(atom_summary),
        "n_samples": len({r["sample"] for r in atom_summary}),
        "mass_unit": mass_unit,
        "max_core_mb": round(max_core_bp / 1e6, 3),
        "table_rows": table_rows,
        "dual_scan": dual_scan,
        "dual_scan_list": dual_scan_list,
        "locus_portrait": locus_portrait,
        "locus_portrait_list": locus_portrait_list,
        "spacing": {
            "lags": lags,
            "density": spec_density,
            "dom_period": dom_period,
            "dimer_period": dimer_period,
            "n_sat": lib_stats.get("n_sat", 0),
            "n_rep": lib_stats.get("n_rep", 0),
        },
        "barcodes": barcode_tracks,
        "div_hist": {
            "unit": mass_unit,
            "sat_bins": [round(v, 4) for v in sat_bins],
            "rep_bins": [round(v, 4) for v in rep_bins],
            "young_pct": round((young_bp / total_bp * 100.0) if total_bp > 0 else 0.0, 1),
        },
        "onion_2d": {
            "sat_grad": sat_grad,
            "rep_grad": rep_grad,
        },
        "synteny": {
            "tracks": barcode_tracks[:5],
            "ribbons": synteny_ribbons,
        },
        "turnover": {
            "unit": mass_unit,
            "rows": turnover_rows,
            "pair_dots": pair_dots,
            "corr_r": corr_r,
        },
    }
