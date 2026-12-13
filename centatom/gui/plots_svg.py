"""Extract real CentAtom pipeline data for the interactive Arial SVG studio and export editable SVG/PDF/PNG/TIFF/XLSX."""

from __future__ import annotations

import base64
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

from ..fast_kmer import canonical_kmers, tfidf_matrix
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
    tokens = re.findall(r"[MLQZCmlqzc]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d_attr or "")
    verts = []
    codes = []
    i = 0
    cmd = None
    while i < len(tokens):
        tok = tokens[i]
        if re.match(r"^[MLQZCmlqzc]$", tok):
            cmd = tok.upper()
            i += 1
            if cmd == "Z":
                verts.append((0.0, 0.0))
                codes.append(MplPath.CLOSEPOLY)
                cmd = None
            continue
        if cmd in ("M", "L") and i + 1 < len(tokens):
            x = float(tokens[i]) + dx
            y = height - (float(tokens[i + 1]) + dy)
            verts.append((x, y))
            codes.append(MplPath.MOVETO if cmd == "M" else MplPath.LINETO)
            if cmd == "M":
                cmd = "L"
            i += 2
        elif cmd == "Q" and i + 3 < len(tokens):
            cx = float(tokens[i]) + dx
            cy = height - (float(tokens[i + 1]) + dy)
            x = float(tokens[i + 2]) + dx
            y = height - (float(tokens[i + 3]) + dy)
            verts.append((cx, cy))
            codes.append(MplPath.CURVE3)
            verts.append((x, y))
            codes.append(MplPath.CURVE3)
            i += 4
        elif cmd == "C" and i + 5 < len(tokens):
            c1x = float(tokens[i]) + dx
            c1y = height - (float(tokens[i + 1]) + dy)
            c2x = float(tokens[i + 2]) + dx
            c2y = height - (float(tokens[i + 3]) + dy)
            x = float(tokens[i + 4]) + dx
            y = height - (float(tokens[i + 5]) + dy)
            verts.extend([(c1x, c1y), (c2x, c2y), (x, y)])
            codes.extend([MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
            i += 6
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
                fc, fa = _parse_color_and_alpha(
                    node.attrib.get("fill", "#000000"),
                    node.attrib.get("fill-opacity") or node.attrib.get("opacity"),
                )
                ec, ea = _parse_color_and_alpha(
                    node.attrib.get("stroke", "none"),
                    node.attrib.get("stroke-opacity") or node.attrib.get("opacity"),
                )
                lw = _safe_float(node.attrib.get("stroke-width"), 0.6) * 0.75
                circ = mpatches.Circle(
                    (cx, cy), r,
                    facecolor=fc if fc else "none",
                    edgecolor=ec if ec else "none",
                    linewidth=lw if ec else 0.0,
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

            elif tag == "image":
                href = (
                    node.attrib.get("href")
                    or node.attrib.get("{http://www.w3.org/1999/xlink}href")
                    or ""
                )
                if href.startswith("data:image/png;base64,"):
                    x = _safe_float(node.attrib.get("x"), 0.0) + nx
                    y_top = _safe_float(node.attrib.get("y"), 0.0) + ny
                    w = _safe_float(node.attrib.get("width"), 0.0)
                    h = _safe_float(node.attrib.get("height"), 0.0)
                    y_bot = vb_h - (y_top + h)
                    try:
                        raw_png = base64.b64decode(href.split(",", 1)[1])
                        img_arr = plt.imread(io.BytesIO(raw_png), format="png")
                        ax.imshow(
                            img_arr,
                            extent=(x, x + w, y_bot, y_bot + h),
                            aspect="auto",
                            interpolation="nearest",
                        )
                        ax.set_xlim(0.0, vb_w)
                        ax.set_ylim(0.0, vb_h)
                    except Exception:
                        pass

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


CACHE_SCHEMA_VER = 3


def _weighted_quantiles(vals: list[float] | np.ndarray, weights: list[float] | np.ndarray, qs=(0.25, 0.50, 0.75)):
    v = np.asarray(vals, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    mask = np.isfinite(v) & np.isfinite(w) & (w > 0)
    if not mask.any():
        return [None for _ in qs]
    v, w = v[mask], w[mask]
    order = np.argsort(v)
    v, w = v[order], w[order]
    cw = np.cumsum(w)
    tot = cw[-1]
    if tot <= 0:
        return [None for _ in qs]
    return [float(v[min(len(v) - 1, int(np.searchsorted(cw, q * tot)))]) for q in qs]


def _spacing_from_seq_chunks(chunks: list[tuple[bytes, float]], max_lag: int = 400):
    """Vectorized 1-bp canonical 12-mer 1st+2nd neighbor self-spacing spectrum (Manuscript Fig. S1B algorithm)."""
    bins = np.arange(50, max_lag + 2)
    counts = np.zeros(max_lag - 50 + 1, dtype=np.float64)
    total_valid = 0
    for seq, weight in chunks:
        if len(seq) < 60:
            continue
        codes = canonical_kmers(seq, 12)
        valid_idx = np.flatnonzero(codes >= 0)
        if valid_idx.size < 4:
            continue
        total_valid += int(valid_idx.size)
        valid_codes = codes[valid_idx]
        order = np.argsort(valid_codes, kind="mergesort")
        sc, sp = valid_codes[order], valid_idx[order]
        same1 = sc[1:] == sc[:-1]
        d1 = sp[1:] - sp[:-1]
        sel1 = d1[same1 & (d1 >= 50) & (d1 <= max_lag)]
        if sel1.size:
            c1, _ = np.histogram(sel1, bins=bins)
            counts += weight * c1
        if sc.size > 2:
            same2 = sc[2:] == sc[:-2]
            d2 = sp[2:] - sp[:-2]
            sel2 = d2[same2 & (d2 >= 50) & (d2 <= max_lag)]
            if sel2.size:
                c2, _ = np.histogram(sel2, bins=bins)
                counts += 0.5 * weight * c2

    lags = list(range(50, max_lag + 1))
    smoothed = np.convolve(counts, np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]), mode="same")
    # Require a genuine tandem enrichment above baseline noise (as in Fig. S1B)
    raw_density = smoothed / max(1, total_valid)
    peak_slice = smoothed[5:] if len(smoothed) > 5 else smoothed
    peak_val = float(peak_slice.max()) if peak_slice.size else 0.0
    baseline_med = float(np.median(smoothed)) if smoothed.size else 0.0
    has_peak = peak_val > 0 and (raw_density.max() >= 0.008 or peak_val >= max(8.0, 3.2 * baseline_med))
    if has_peak:
        dom_lag = int(55 + np.argmax(smoothed[5:]))
        norm_vals = [round(float(v / peak_val), 4) for v in smoothed]
        dimer_lag = dom_lag * 2 if dom_lag * 2 <= max_lag else 0
    else:
        dom_lag = 0
        dimer_lag = 0
        scale = max(peak_val * 4.0, 1.0)
        norm_vals = [round(float(v / scale), 4) for v in smoothed]
    return counts, lags, norm_vals, dom_lag, dimer_lag


def _compute_12mer_spacing_spectrum(lib_fasta: Path, max_lag: int = 400):
    """Compute canonical 12-mer self-spacing density (1-bp step) from de novo library templates."""
    chunks: list[tuple[bytes, float]] = []
    if lib_fasta.is_file():
        for name, seq in read_fasta(lib_fasta):
            if len(seq) >= 60:
                chunks.append((seq[:30000], 3.0 if "_SAT_" in name else 0.5))
    _, lags, norm_vals, dom_lag, dimer_lag = _spacing_from_seq_chunks(chunks, max_lag=max_lag)
    return lags, norm_vals, dom_lag, dimer_lag


def _compute_selfsim_upper_b64(seq: bytes, n_bins: int = 240) -> tuple[float, int, str]:
    """Compute ultra-fine 240x240 TF-IDF cosine self-similarity upper triangle (exact Manuscript Fig. 1D algorithm)."""
    L = len(seq)
    win_kb = max(1, int(round(L / max(1, n_bins) / 1000.0)))
    if L < n_bins * 20:
        return 0.28, win_kb, ""
    edges = np.linspace(0, L, n_bins + 1, dtype=int)
    sample_rate = 16 if L <= 10_000_000 else 32
    mat = tfidf_matrix((seq[edges[b]:edges[b + 1]] for b in range(n_bins)), sample_rate=sample_rate)
    S = (mat @ mat.T).toarray()
    np.fill_diagonal(S, 0.0)
    pos = S[np.triu_indices(n_bins, k=1)]
    vmax = float(np.quantile(pos, 0.985)) if pos.size and pos.max() > 0 else 0.28
    vmax = max(vmax, 0.04)
    vmin = float(np.quantile(pos, 0.25)) if pos.size else 0.0

    # Match Fig. 1D diagonal treatment: diagonal reflects local array self-similarity while single-copy arms stay 0
    for idx in range(n_bins):
        nb_vals = []
        if idx > 0:
            nb_vals.append(S[idx, idx - 1])
        if idx + 1 < n_bins:
            nb_vals.append(S[idx, idx + 1])
        S[idx, idx] = max(nb_vals) if nb_vals else 0.0

    tri = S[np.triu_indices(n_bins, k=0)]
    denom = max(vmax - vmin, 1e-5)
    scaled = np.clip(np.rint(((tri - vmin) / denom) * 254.0) + 1.0, 1.0, 255.0)
    u8 = np.where(tri <= vmin * 0.6, 0, scaled).astype(np.uint8)
    b64 = base64.b64encode(u8.tobytes()).decode("ascii")
    return round(vmax, 2), win_kb, b64


def _ensure_locus_sequence_cache(outdir: Path, refine_rows: list[dict], n_selfsim_bins: int = 240, sequence_cache=None) -> dict:
    """Compute and cache per-locus 240x240 TF-IDF self-similarity matrices + 1-bp monomer spectra once per run."""
    cache_path = outdir / "refine" / "studio_locus_cache.json"
    expected_keys = [f"{r['sample']}/{r['chrom']}" for r in refine_rows[:24]]
    if cache_path.is_file():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if (
                cached.get("schema") == CACHE_SCHEMA_VER
                and cached.get("keys") == expected_keys
                and cached.get("n_bins") == n_selfsim_bins
                and "loci" in cached
            ):
                return cached
        except Exception:
            pass

    from ..io_utils import SequenceSource

    win_sources = []
    meta_by_key = {}
    for r in refine_rows[:24]:
        s0 = _safe_int(r.get("start0"), 0)
        s1 = _safe_int(r.get("end0"), 0)
        c0 = _safe_int(r.get("refined_start0"), s0)
        c1 = _safe_int(r.get("refined_end0"), s1)
        core_len = max(1, c1 - c0)
        # Symmetric ~45% pericentromeric flanks on each side (matching Manuscript Fig. 1D proportions)
        avail_flank = max(0, max(c0 - s0, s1 - c1))
        flank = min(avail_flank, max(250_000, min(4_500_000, int(0.45 * core_len))))
        w0 = max(s0, c0 - flank)
        w1 = min(s1, c1 + flank) if s1 > w0 else c1
        fasta_p = Path(r["fasta_path"])
        key_str = f"{r['sample']}/{r['chrom']}"
        meta_by_key[key_str] = (w0, w1, c0, c1)
        if fasta_p.is_file() and w1 > w0:
            win_sources.append(SequenceSource(
                sample=r["sample"],
                chrom=r["chrom"],
                path=fasta_p,
                record=r.get("record") or r["chrom"],
                start0=w0,
                end0=w1,
            ))

    loci_data = {}
    pooled_counts = np.zeros(351, dtype=np.float64)
    if win_sources:
        try:
            for src, win_seq in load_sequences(win_sources, sequence_cache):
                key_str = f"{src.sample}/{src.chrom}"
                w0, w1, c0, c1 = meta_by_key[key_str]
                vmax_s, win_kb, b64_s = _compute_selfsim_upper_b64(win_seq, n_bins=n_selfsim_bins)
                rel_c0 = max(0, c0 - w0)
                rel_c1 = min(len(win_seq), c1 - w0)
                core_seq = win_seq[rel_c0:rel_c1]
                if len(core_seq) <= 250_000:
                    chunks = [(core_seq, 1.0)]
                else:
                    mid = len(core_seq) // 2
                    chunks = [
                        (core_seq[max(0, mid - 125_000):min(len(core_seq), mid + 125_000)], 1.0),
                        (core_seq[:60_000], 0.5),
                        (core_seq[-60_000:], 0.5),
                    ]
                cnts, lags, dens, dom_p, dim_p = _spacing_from_seq_chunks(chunks, max_lag=400)
                pooled_counts += cnts
                loci_data[key_str] = {
                    "win_start0": w0,
                    "win_end0": w1,
                    "n_bins": n_selfsim_bins,
                    "win_kb": win_kb,
                    "selfsim_vmax": vmax_s,
                    "selfsim_b64": b64_s,
                    "spacing": {
                        "lags": lags,
                        "density": dens,
                        "dom_period": dom_p,
                        "dimer_period": dim_p,
                    },
                }
        except Exception:
            pass

    lags_all = list(range(50, 401))
    sm_all = np.convolve(pooled_counts, np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]), mode="same")
    pk_all = float(sm_all[5:].max()) if pooled_counts.sum() > 0 else 0.0
    base_all = float(np.median(sm_all)) if sm_all.size else 0.0
    if pk_all > 0 and pk_all >= max(8.0, 3.0 * base_all):
        dom_all = int(55 + np.argmax(sm_all[5:]))
        dens_all = [round(float(v / pk_all), 4) for v in sm_all]
        dim_all = dom_all * 2 if dom_all * 2 <= 400 else 0
    else:
        dom_all, dim_all, dens_all = 0, 0, [round(float(v / max(pk_all * 4.0, 1.0)), 4) for v in sm_all] if pooled_counts.sum() > 0 else []

    result = {
        "schema": CACHE_SCHEMA_VER,
        "n_bins": n_selfsim_bins,
        "keys": expected_keys,
        "loci": loci_data,
        "pooled_spacing": {
            "lags": lags_all,
            "density": dens_all,
            "dom_period": dom_all,
            "dimer_period": dim_all,
        } if dens_all else None,
    }
    if refine_rows and (outdir / "refine").is_dir():
        try:
            cache_path.write_text(json.dumps(result), encoding="utf-8")
        except OSError:
            pass
    return result


def _rank_clusters(atoms: list[dict]) -> tuple[dict[str, int], list[dict]]:
    """Map repeat clusters to crisp subfamily color slots (0: SAT I, 1: SAT II, 2: Minor SAT, 3: REP I, 4: REP II, 5: Other REP)."""
    sat_bp: Counter = Counter()
    rep_bp: Counter = Counter()
    fam_by_cls: dict[str, Counter] = defaultdict(Counter)
    for a in atoms:
        cls = a["cluster"] or a["channel"]
        if a["channel"] == "SAT":
            sat_bp[cls] += a["bp"]
        else:
            rep_bp[cls] += a["bp"]
        if a.get("family") and a["family"] != cls:
            fam_by_cls[cls][a["family"]] += a["bp"]

    rank_map: dict[str, int] = {}
    legend_items: list[dict] = []
    for idx, (cls, bp_val) in enumerate(sat_bp.most_common()):
        slot = 0 if idx == 0 else (1 if idx == 1 else 2)
        rank_map[cls] = slot
        if idx < 2:
            fam = fam_by_cls[cls].most_common(1)[0][0] if fam_by_cls[cls] else ""
            short_cls = cls.replace("SAT_C_", "SAT ").replace("REP_C_", "REP ")
            lbl = f"{short_cls} ({fam[:11]})" if fam else cls.replace("SAT_C_", "SAT subfamily ")
            legend_items.append({"slot": slot, "label": lbl[:22], "bp": bp_val})
    for idx, (cls, bp_val) in enumerate(rep_bp.most_common()):
        slot = 3 if idx == 0 else (4 if idx == 1 else 5)
        rank_map[cls] = slot
        if idx < 2:
            fam = fam_by_cls[cls].most_common(1)[0][0] if fam_by_cls[cls] else ""
            short_cls = cls.replace("REP_C_", "REP ").replace("SAT_C_", "SAT ")
            lbl = f"{short_cls} ({fam[:11]})" if fam else cls.replace("REP_C_", "Retro-TE ")
            legend_items.append({"slot": slot, "label": lbl[:22], "bp": bp_val})
    return rank_map, legend_items


def _compress_barcode_segments(
    atoms: list[dict],
    span_start: int,
    span_end: int,
    coord_denom: float,
    coord_origin: int,
    n_bins: int = 340,
    rank_map: dict[str, int] | None = None,
) -> list[dict]:
    """High-resolution 340-column physical barcode preserving narrow nested retrotransposon islands & subfamily slots."""
    span = max(1, span_end - span_start)
    denom = max(1.0, float(coord_denom))
    if not atoms:
        return []
    if len(atoms) <= n_bins:
        segs = []
        for a in atoms:
            s0 = max(span_start, a["start0"])
            s1 = min(span_end, a["end0"])
            if s1 > s0:
                cls = a["cluster"] or a["channel"]
                slot = rank_map.get(cls, 0 if a["channel"] == "SAT" else 3) if rank_map else (0 if a["channel"] == "SAT" else 3)
                segs.append({
                    "u0": round((s0 - coord_origin) / denom, 4),
                    "u1": round((s1 - coord_origin) / denom, 4),
                    "ch": a["channel"],
                    "cls": cls,
                    "slot": slot,
                    "djc": round(a["div_jc"], 4),
                })
        return segs

    bin_w = span / n_bins
    bin_sat = np.zeros(n_bins, dtype=np.float64)
    bin_rep = np.zeros(n_bins, dtype=np.float64)
    bin_cls: list[Counter] = [Counter() for _ in range(n_bins)]
    bin_djc = np.zeros(n_bins, dtype=np.float64)

    for a in atoms:
        a0 = max(span_start, a["start0"])
        a1 = min(span_end, a["end0"])
        if a1 <= a0:
            continue
        cls = a["cluster"] or a["channel"]
        b_lo = max(0, min(n_bins - 1, int((a0 - span_start) / bin_w)))
        b_hi = max(0, min(n_bins - 1, int((a1 - 1 - span_start) / bin_w)))
        for b in range(b_lo, b_hi + 1):
            p0 = span_start + b * bin_w
            p1 = p0 + bin_w
            ov = max(0.0, min(p1, a1) - max(p0, a0))
            if ov > 0:
                if a["channel"] == "SAT":
                    bin_sat[b] += ov
                else:
                    bin_rep[b] += ov
                bin_cls[b][(a["channel"], cls)] += ov
                bin_djc[b] += ov * a["div_jc"]

    raw_bins = []
    for b in range(n_bins):
        tot = bin_sat[b] + bin_rep[b]
        if tot <= 0:
            raw_bins.append(None)
            continue
        # Preserve nested retrotransposon islands (e.g., 5-12 kb ATHILA in 2.6 Mb CEN180) when REP >= 22% of column
        chosen_ch = "REP" if bin_rep[b] >= 0.22 * tot else "SAT"
        candidates = {cls: w for (ch, cls), w in bin_cls[b].items() if ch == chosen_ch}
        if not candidates:
            (chosen_ch, best_cls), _ = bin_cls[b].most_common(1)[0]
        else:
            best_cls = max(candidates, key=candidates.get)
        slot = rank_map.get(best_cls, 0 if chosen_ch == "SAT" else 3) if rank_map else (0 if chosen_ch == "SAT" else 3)
        p0 = span_start + b * bin_w
        p1 = p0 + bin_w
        raw_bins.append({
            "u0": (p0 - coord_origin) / denom,
            "u1": (p1 - coord_origin) / denom,
            "ch": chosen_ch,
            "cls": best_cls,
            "slot": slot,
            "djc": bin_djc[b] / tot,
        })

    merged = []
    for item in raw_bins:
        if item is None:
            continue
        if (
            merged
            and merged[-1]["ch"] == item["ch"]
            and merged[-1]["slot"] == item["slot"]
            and abs(merged[-1]["u1"] - item["u0"]) < 1e-4
        ):
            merged[-1]["u1"] = item["u1"]
            merged[-1]["djc"] = 0.5 * (merged[-1]["djc"] + item["djc"])
        else:
            merged.append(dict(item))
    for seg in merged:
        seg["u0"] = round(seg["u0"], 4)
        seg["u1"] = round(seg["u1"], 4)
        seg["djc"] = round(seg["djc"], 4)
    return merged


def _compute_core_synteny_links(core_manifest_path: Path, ordered_keys: list[tuple[str, str]], n_bins: int = 24, sequence_cache=None):
    """Compute exact TF-IDF k-mer collinear & inverted synteny blocks between adjacent ordered cores."""
    if not core_manifest_path.is_file() or len(ordered_keys) < 2:
        return []
    try:
        sources = manifest_sources(core_manifest_path)
        wanted = set(ordered_keys[:8])
        filtered_sources = [s for s in sources if (s.sample, s.chrom) in wanted]
        seq_map = {(src.sample, src.chrom): seq for src, seq in load_sequences(filtered_sources, sequence_cache)}
    except Exception:
        return []

    comp = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
    ribbons = []
    for r in range(min(len(ordered_keys) - 1, 7)):
        ka, kb = ordered_keys[r], ordered_keys[r + 1]
        if ka not in seq_map or kb not in seq_map:
            continue
        sa = seq_map[ka]
        sb = seq_map[kb]
        sb_rev = sb.translate(comp)[::-1]
        ea = np.linspace(0, max(1, len(sa)), n_bins + 1, dtype=int)
        eb = np.linspace(0, max(1, len(sb)), n_bins + 1, dtype=int)
        chunks_all = (
            [sa[ea[b]:ea[b + 1]] for b in range(n_bins)]
            + [sb[eb[b]:eb[b + 1]] for b in range(n_bins)]
            + [sb_rev[eb[b]:eb[b + 1]] for b in range(n_bins)]
        )
        try:
            mat = tfidf_matrix(chunks_all, sample_rate=16)
            va = mat[:n_bins]
            vb_f = mat[n_bins:2 * n_bins]
            vb_r = mat[2 * n_bins:]
            sim_f = (va @ vb_f.T).toarray()
            sim_r = (va @ vb_r.T).toarray()
        except Exception:
            continue
        for blk in range(6):
            s0 = int(round(blk * n_bins / 6))
            s1 = int(round((blk + 1) * n_bins / 6))
            if s1 <= s0:
                continue
            best_f = int(np.argmax(sim_f[s0:s1].mean(axis=0)))
            score_f = float(sim_f[s0:s1].mean(axis=0)[best_f])
            best_r = int(np.argmax(sim_r[s0:s1].mean(axis=0)))
            score_r = float(sim_r[s0:s1].mean(axis=0)[best_r])
            if max(score_f, score_r) < 0.04:
                continue
            inverted = score_r > score_f * 1.12
            t_center = (n_bins - 1 - best_r) if inverted else best_f
            bw_rel = (s1 - s0) / n_bins
            t0 = max(0.0, t_center / n_bins - 0.5 * bw_rel)
            t1 = min(1.0, t0 + bw_rel)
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


def _build_div_hist_entry(
    atoms: list[dict],
    chrom_id: str,
    label: str,
    rank_map: dict[str, int] | None = None,
    summary_bars: list[dict] | None = None,
) -> dict:
    """28-bin physical divergence spectrum (0.00..0.14, step 0.005) + Panel B summary (Manuscript plot.py _age_figure)."""
    total_bp = sum(a["bp"] for a in atoms)
    use_kb = total_bp < 1_500_000
    mass_scale = 1e3 if use_kb else 1e6
    mass_unit = "kb" if use_kb else "Mb"
    n_div_bins = 28
    step = 0.005
    sat1_bins = [0.0] * n_div_bins
    sat2_bins = [0.0] * n_div_bins
    rep1_bins = [0.0] * n_div_bins
    rep2_bins = [0.0] * n_div_bins
    young_bp = 0
    for a in atoms:
        idx = min(n_div_bins - 1, max(0, int(a["div_jc"] / step)))
        cls = a["cluster"] or a["channel"]
        slot = rank_map.get(cls, 0 if a["channel"] == "SAT" else 3) if rank_map else (0 if a["channel"] == "SAT" else 3)
        val = a["bp"] / mass_scale
        if a["channel"] == "SAT":
            if slot == 0:
                sat1_bins[idx] += val
            else:
                sat2_bins[idx] += val
        else:
            if slot == 3:
                rep1_bins[idx] += val
            else:
                rep2_bins[idx] += val
        if a["div_jc"] <= 0.03:
            young_bp += a["bp"]

    sat_bins = [s1 + s2 for s1, s2 in zip(sat1_bins, sat2_bins)]
    rep_bins = [r1 + r2 for r1, r2 in zip(rep1_bins, rep2_bins)]
    max_bin = max((s + r for s, r in zip(sat_bins, rep_bins)), default=0.0)
    _, med_djc, _ = _weighted_quantiles([a["div_jc"] for a in atoms], [a["bp"] for a in atoms]) if atoms else (None, None, None)
    return {
        "chrom": chrom_id,
        "label": label,
        "unit": mass_unit,
        "n_bins": n_div_bins,
        "sat1_bins": [round(v, 4) for v in sat1_bins],
        "sat2_bins": [round(v, 4) for v in sat2_bins],
        "rep1_bins": [round(v, 4) for v in rep1_bins],
        "rep2_bins": [round(v, 4) for v in rep2_bins],
        "sat_bins": [round(v, 4) for v in sat_bins],
        "rep_bins": [round(v, 4) for v in rep_bins],
        "max_bin": round(max_bin, 4),
        "young_pct": round((young_bp / total_bp * 100.0) if total_bp > 0 else 0.0, 1),
        "median_djc": round(med_djc, 3) if med_djc is not None else 0.0,
        "summary_bars": summary_bars or [],
    }


def _build_onion_entry(rows_subset: list[dict], per_core_atoms: dict, chrom_id: str, label: str) -> dict:
    """2-Panel Spatial Divergence Gradient & Age-Band Composition (exact Manuscript plot.py _gradient_figure)."""
    n_rel = 20
    # Collect per-core mean dJC in each bin (for multi-core IQR) AND pooled atom dJC weights (for single-core IQR)
    per_core_sat = []
    per_core_rep = []
    atom_sat_bins: list[list[tuple[float, float]]] = [[] for _ in range(n_rel)]
    atom_rep_bins: list[list[tuple[float, float]]] = [[] for _ in range(n_rel)]
    age_mass = np.zeros((2, 3, n_rel), dtype=np.float64)  # [channel(SAT=0,REP=1), age_band(0,1,2), bin]

    for row in rows_subset:
        key = (row["sample"], row["chrom"])
        c0, c1 = _safe_int(row["start0"]), _safe_int(row["end0"])
        span = max(1, c1 - c0)
        edges = np.linspace(c0, c1, n_rel + 1)
        c_sw = np.zeros(n_rel, dtype=np.float64)
        c_sd = np.zeros(n_rel, dtype=np.float64)
        c_rw = np.zeros(n_rel, dtype=np.float64)
        c_rd = np.zeros(n_rel, dtype=np.float64)

        for a in per_core_atoms.get(key, []):
            first = max(0, int(np.searchsorted(edges, a["start0"], side="right")) - 1)
            last = min(n_rel, int(np.searchsorted(edges, a["end0"], side="left")))
            if first >= last:
                continue
            djc = a["div_jc"]
            band = 0 if djc <= 0.03 else (1 if djc <= 0.08 else 2)
            ch_idx = 0 if a["channel"] == "SAT" else 1
            for b in range(first, last):
                ov = float(min(a["end0"], edges[b + 1]) - max(a["start0"], edges[b]))
                if ov <= 0:
                    continue
                age_mass[ch_idx, band, b] += ov
                if ch_idx == 0:
                    c_sw[b] += ov
                    c_sd[b] += ov * djc
                    atom_sat_bins[b].append((djc, ov))
                else:
                    c_rw[b] += ov
                    c_rd[b] += ov * djc
                    atom_rep_bins[b].append((djc, ov))

        per_core_sat.append(np.where(c_sw > 0, c_sd / np.maximum(c_sw, 1.0), np.nan))
        per_core_rep.append(np.where(c_rw > 0, c_rd / np.maximum(c_rw, 1.0), np.nan))

    def build_series(core_arrs, atom_bins_list):
        med, q25, q75 = [], [], []
        mat = np.vstack(core_arrs) if core_arrs else np.empty((0, n_rel))
        use_across_cores = len(core_arrs) >= 3
        for b in range(n_rel):
            if use_across_cores:
                col = mat[:, b]
                finite = col[np.isfinite(col)]
                if finite.size:
                    lo, md, hi = np.quantile(finite, [0.25, 0.50, 0.75])
                    q25.append(round(float(lo), 4))
                    med.append(round(float(md), 4))
                    q75.append(round(float(hi), 4))
                    continue
            if atom_bins_list[b]:
                vs, ws = zip(*atom_bins_list[b])
                lo, md, hi = _weighted_quantiles(vs, ws)
                q25.append(round(lo, 4) if lo is not None else None)
                med.append(round(md, 4) if md is not None else None)
                q75.append(round(hi, 4) if hi is not None else None)
            else:
                q25.append(None)
                med.append(None)
                q75.append(None)

        # Center (middle 20%: bins 8..11) vs Edge (first 10% + last 10%: bins 0..1 + 18..19)
        c_pairs = [x for b in range(8, 12) for x in atom_bins_list[b]]
        e_pairs = [x for b in (0, 1, 18, 19) for x in atom_bins_list[b]]
        stat_str = ""
        if c_pairs and e_pairs:
            _, c_val, _ = _weighted_quantiles([x[0] for x in c_pairs], [x[1] for x in c_pairs])
            _, e_val, _ = _weighted_quantiles([x[0] for x in e_pairs], [x[1] for x in e_pairs])
            if c_val is not None and e_val is not None:
                delta = c_val - e_val
                stat_str = f"center {c_val:.3f}  edge {e_val:.3f}  Δ {delta:+.3f}"
        return med, q25, q75, stat_str

    sat_med, sat_q25, sat_q75, sat_stat = build_series(per_core_sat, atom_sat_bins)
    rep_med, rep_q25, rep_q75, rep_stat = build_series(per_core_rep, atom_rep_bins)

    # Panel B: 20-bin divergence-band composition (Young <=0.03, Mid 0.03-0.08, Old >0.08) + SAT share (%)
    tot_per_bin = age_mass.sum(axis=(0, 1))
    young_pct, mid_pct, old_pct, sat_share = [], [], [], []
    for b in range(n_rel):
        t = tot_per_bin[b]
        if t > 0:
            young_pct.append(round(float(age_mass[:, 0, b].sum() / t * 100.0), 1))
            mid_pct.append(round(float(age_mass[:, 1, b].sum() / t * 100.0), 1))
            old_pct.append(round(float(age_mass[:, 2, b].sum() / t * 100.0), 1))
            sat_share.append(round(float(age_mass[0, :, b].sum() / t * 100.0), 1))
        else:
            young_pct.append(0.0)
            mid_pct.append(0.0)
            old_pct.append(0.0)
            sat_share.append(None)

    vals = [v for v in (*sat_q75, *rep_q75, *sat_med, *rep_med) if v is not None]
    return {
        "chrom": chrom_id,
        "label": label,
        "n_cores": len(rows_subset),
        "sat_grad": sat_med,
        "sat_q25": sat_q25,
        "sat_q75": sat_q75,
        "sat_stat": f"SAT · {sat_stat}" if sat_stat else "",
        "rep_grad": rep_med,
        "rep_q25": rep_q25,
        "rep_q75": rep_q75,
        "rep_stat": f"REP · {rep_stat}" if rep_stat else "",
        "young_pct": young_pct,
        "mid_pct": mid_pct,
        "old_pct": old_pct,
        "sat_share": sat_share,
        "max_djc": round(max(vals, default=0.08), 4),
    }


def _nat_sort_key(text: str):
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", str(text))]


def _collect_cli_figures(plot_dir: Path, summary_rows: list[dict], multi_sample: bool) -> dict:
    """Index existing CLI-rendered PNG/PDF/SVG figures under `outdir/plot` for GUI Figures 2, 3, and 7."""
    result = {"locus_portrait": [], "spacing_spec": [], "synteny_pan": []}
    if not plot_dir.is_dir():
        return result

    def existing_formats(stem_path: Path) -> list[str]:
        return [ext for ext in ("png", "pdf", "svg")
                if (stem_path.parent / f"{stem_path.name}.{ext}").is_file()]

    # 1. locus_portraits/portrait_<sample>_<chrom>.png
    portraits_dir = plot_dir / "locus_portraits"
    if portraits_dir.is_dir():
        known_by_stem: dict[str, tuple[str, str]] = {}
        for row in summary_rows:
            s_id, c_id = row["sample"], row["chrom"]
            safe = f"portrait_{s_id}_{c_id}".replace("/", "_")
            known_by_stem[safe] = (s_id, c_id)
        entries = []
        for png_path in portraits_dir.glob("portrait_*.png"):
            stem_name = png_path.stem
            if stem_name in known_by_stem:
                s_id, c_id = known_by_stem[stem_name]
                lbl = f"{s_id} · {c_id}" if multi_sample else c_id
            else:
                c_id = stem_name.removeprefix("portrait_")
                s_id = ""
                lbl = c_id
            entries.append((
                _nat_sort_key(c_id),
                _nat_sort_key(s_id),
                {
                    "label": lbl,
                    "stem": f"locus_portraits/{stem_name}",
                    "formats": existing_formats(portraits_dir / stem_name),
                },
            ))
        entries.sort(key=lambda it: (it[0], it[1]))
        result["locus_portrait"] = [it[2] for it in entries]

    # 2. fig6b_monomer_periodicity.png
    spec_stem = plot_dir / "fig6b_monomer_periodicity"
    if spec_stem.with_suffix(".png").is_file():
        result["spacing_spec"] = [{
            "label": "All cores",
            "stem": "fig6b_monomer_periodicity",
            "formats": existing_formats(spec_stem),
        }]

    # 3. pangenome_synteny/synteny_<chrom>.png
    syn_dir = plot_dir / "pangenome_synteny"
    if syn_dir.is_dir():
        known_chrom_by_stem = {
            f"synteny_{row['chrom']}".replace("/", "_"): row["chrom"]
            for row in summary_rows
        }
        syn_entries = []
        for png_path in syn_dir.glob("synteny_*.png"):
            stem_name = png_path.stem
            c_id = known_chrom_by_stem.get(stem_name, stem_name.removeprefix("synteny_"))
            syn_entries.append((
                _nat_sort_key(c_id),
                {
                    "label": c_id,
                    "stem": f"pangenome_synteny/{stem_name}",
                    "formats": existing_formats(syn_dir / stem_name),
                },
            ))
        syn_entries.sort(key=lambda it: it[0])
        result["synteny_pan"] = [it[1] for it in syn_entries]

    return result


def build_studio_payload(outdir: Path, *, sequence_cache=None) -> dict:
    """Read a completed (or partial) CentAtom run directory and return structured data for all interactive plots."""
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
    unique_samples = sorted({r["sample"] for r in (atom_summary or refine_rows)})
    multi_sample = len(unique_samples) > 1

    # 1. Summary Table Rows & BED/Excel export
    table_rows = []
    summary_source = atom_summary if atom_summary else refine_rows
    for row in summary_source:
        key = (row["sample"], row["chrom"])
        ref_r = refine_by_key.get(key, row)
        seq_end = _safe_int(ref_r.get("end0"), _safe_int(row.get("end0"), 0))
        seq_start = _safe_int(ref_r.get("start0"), 0)
        chr_len_bp = max(seq_end - seq_start, 1)
        c_start = _safe_int(row.get("start0") if atom_summary else row.get("refined_start0"))
        c_end = _safe_int(row.get("end0") if atom_summary else row.get("refined_end0"))
        core_bp = max(1, c_end - c_start)
        sat_pct = round(_safe_float(row.get("sat_fraction"), 0.0) * 100.0, 1)
        rep_pct = round(_safe_float(row.get("rep_fraction"), 0.0) * 100.0, 1)
        branch = ref_r.get("selected_mode") or ("satellite" if sat_pct >= rep_pct else "te")
        med_djc = row.get("median_div_jc")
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
            "median_div_jc": round(float(med_djc), 4) if med_djc else "",
        })

    if atom_summary and table_rows:
        try:
            write_summary_xlsx(table_rows, outdir / "CentAtom_Summary.xlsx")
        except OSError:
            pass

    # Sequence-derived cache (240x240 TF-IDF self-similarity matrices + 1-bp monomer spectra)
    seq_cache = _ensure_locus_sequence_cache(outdir, refine_rows, n_selfsim_bins=240, sequence_cache=sequence_cache)
    cached_loci = seq_cache.get("loci", {})

    # 2. Figure 1: Dual-Signal Whole-Chromosome Scan (Manuscript Fig. 1B, C fine resolution)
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
        disp_lbl = f"{r0['sample']}/{r0['chrom']}" if multi_sample else r0["chrom"]
        if prof_rows:
            step = max(1, len(prof_rows) // 320)
            sampled = prof_rows[::step][:340]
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
                "chrom": disp_lbl,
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
                    "family": (a.get("known_family") or "").strip(),
                }
                atoms.append(rec)
                all_atoms.append(rec)
        per_core_atoms[key] = atoms

    global_rank_map, global_legend = _rank_clusters(all_atoms)

    # Figure 3: 12-mer Monomer Periodicity Spectrum (All + per-chromosome switcher!)
    lib_lags, lib_dens, lib_dom, lib_dim = _compute_12mer_spacing_spectrum(lib_dir / "centatom_lib.fa")
    pooled_sp = seq_cache.get("pooled_spacing")
    if pooled_sp and pooled_sp.get("lags"):
        lags, spec_density, dom_period, dimer_period = (
            pooled_sp["lags"], pooled_sp["density"], pooled_sp["dom_period"], pooled_sp["dimer_period"]
        )
    else:
        lags, spec_density, dom_period, dimer_period = lib_lags, lib_dens, lib_dom, lib_dim
    if lib_stats.get("sat_periods_bp") and not dom_period:
        dom_period = int(lib_stats["sat_periods_bp"][0])
        dimer_period = dom_period * 2 if dom_period * 2 <= 400 else 0

    spacing_list = []
    if len(refine_rows) > 1:
        spacing_list.append({
            "chrom": "ALL",
            "label": "All Chromosomes",
            "lags": lags,
            "density": spec_density,
            "dom_period": dom_period,
            "dimer_period": dimer_period,
        })
    for r0 in refine_rows[:24]:
        k_str = f"{r0['sample']}/{r0['chrom']}"
        disp_lbl = k_str if multi_sample else r0["chrom"]
        loc_sp = cached_loci.get(k_str, {}).get("spacing")
        if loc_sp:
            spacing_list.append({
                "chrom": disp_lbl,
                "label": f"{r0['sample']} {r0['chrom']}",
                "lags": loc_sp["lags"],
                "density": loc_sp["density"],
                "dom_period": loc_sp["dom_period"],
                "dimer_period": loc_sp["dimer_period"],
            })

    # Figure 4: Non-overlapping physical barcodes (340-column subfamily resolution + dual dJC strip)
    barcode_tracks = []
    barcode_detail_list = []
    max_core_bp = max(
        (_safe_int(r["end0"]) - _safe_int(r["start0"]) for r in atom_summary),
        default=1,
    )
    for row in atom_summary[:24]:
        key = (row["sample"], row["chrom"])
        disp_lbl = f"{row['sample']}/{row['chrom']}" if multi_sample else row["chrom"]
        c0 = _safe_int(row["start0"])
        c1 = _safe_int(row["end0"])
        span = max(1, c1 - c0)
        atoms_k = per_core_atoms.get(key, [])
        segs_scaled = _compress_barcode_segments(atoms_k, c0, c1, max_core_bp, c0, n_bins=340, rank_map=global_rank_map)
        segs_unit = _compress_barcode_segments(atoms_k, c0, c1, span, c0, n_bins=340, rank_map=global_rank_map)
        sat_pct = round(_safe_float(row.get("sat_fraction"), 0.0) * 100.0, 1)
        rep_pct = round(_safe_float(row.get("rep_fraction"), 0.0) * 100.0, 1)
        rep_kb = int(round(sum(a["bp"] for a in atoms_k if a["channel"] != "SAT") / 1000.0))

        # Miniature 14-bin dJC spark-histogram for Figure 7 Panel C (Manuscript Fig. 4C / 5C)
        spark_sat = [0.0] * 14
        spark_rep = [0.0] * 14
        for a in atoms_k:
            bi = min(13, max(0, int(a["div_jc"] / 0.01)))
            if a["channel"] == "SAT":
                spark_sat[bi] += a["bp"] / 1e6
            else:
                spark_rep[bi] += a["bp"] / 1e6

        if len(barcode_tracks) < 16:
            barcode_tracks.append({
                "chrom": disp_lbl,
                "label": disp_lbl,
                "span_frac": round(span / max_core_bp, 4),
                "core_mb": round(span / 1e6, 3),
                "sat_pct": sat_pct,
                "rep_kb": rep_kb,
                "segments": segs_scaled,
                "unit_segments": segs_unit,
                "spark_sat": [round(v, 4) for v in spark_sat],
                "spark_rep": [round(v, 4) for v in spark_rep],
            })

        # Top 4 repeat clusters + 96-bin dJC strip for zoomed single-chromosome detail view
        cls_bp = Counter()
        cls_ch = {}
        for a in atoms_k:
            c_name = a["cluster"] or a["channel"]
            cls_bp[c_name] += a["bp"]
            cls_ch[c_name] = a["channel"]
        sub_tracks = []
        for c_name, bp_val in cls_bp.most_common(4):
            sub_atoms = [a for a in atoms_k if (a["cluster"] or a["channel"]) == c_name]
            sub_segs = _compress_barcode_segments(sub_atoms, c0, c1, span, c0, n_bins=260, rank_map=global_rank_map)
            sub_tracks.append({
                "name": c_name,
                "slot": global_rank_map.get(c_name, 0 if cls_ch[c_name] == "SAT" else 3),
                "channel": cls_ch[c_name],
                "pct": round(bp_val / span * 100.0, 1),
                "mb": round(bp_val / 1e6, 3),
                "segments": sub_segs,
            })

        djc_strip = []
        edges96 = np.linspace(c0, c1, 97)
        for b in range(96):
            p0, p1 = edges96[b], edges96[b + 1]
            ws, ds = 0.0, 0.0
            for a in atoms_k:
                ov = max(0.0, min(p1, a["end0"]) - max(p0, a["start0"]))
                if ov > 0:
                    ws += ov
                    ds += ov * a["div_jc"]
            djc_strip.append(round(ds / ws, 4) if ws > 0 else None)

        barcode_detail_list.append({
            "chrom": disp_lbl,
            "label": f"{row['sample']} {row['chrom']}",
            "start_mb": round(c0 / 1e6, 3),
            "end_mb": round(c1 / 1e6, 3),
            "core_mb": round(span / 1e6, 3),
            "sat_pct": sat_pct,
            "rep_pct": rep_pct,
            "rep_kb": rep_kb,
            "segments": segs_unit,
            "djc_strip": djc_strip,
            "sub_tracks": sub_tracks,
        })

    # Figure 2: Single-Locus Portrait (Manuscript Fig. 1D-G with 108x108 Right-Triangle Heatmap!)
    locus_portrait_list = []
    portrait_rows = atom_summary[:24] if atom_summary else refine_rows[:24]
    for r0 in portrait_rows:
        k0 = (r0["sample"], r0["chrom"])
        k_str = f"{r0['sample']}/{r0['chrom']}"
        disp_lbl = k_str if multi_sample else r0["chrom"]
        ref_r = refine_by_key.get(k0, r0)
        c0 = _safe_int(r0["start0"] if atom_summary else r0["refined_start0"])
        c1 = _safe_int(r0["end0"] if atom_summary else r0["refined_end0"])
        core_span = max(1, c1 - c0)

        loc_cache = cached_loci.get(k_str, {})
        w0 = _safe_int(loc_cache.get("win_start0"), max(0, c0 - int(0.30 * core_span)))
        w1 = _safe_int(loc_cache.get("win_end0"), c1 + int(0.30 * core_span))
        if w1 <= w0:
            w0, w1 = c0, c1
        win_span = max(1, w1 - w0)
        core_u0 = round(max(0.0, (c0 - w0) / win_span), 4)
        core_u1 = round(min(1.0, (c1 - w0) / win_span), 4)

        # Panel B (Fig. 1E): Fine raw score + 3-segment changepoint step fit across [w0, w1]
        fine_prof = [
            p for p in (fine_by_key.get(k0) or [])
            if _safe_int(p["end0"]) >= w0 and _safe_int(p["start0"]) <= w1
        ]
        coarse_prof = [
            p for p in (coarse_by_key.get(k0) or [])
            if _safe_int(p["end0"]) >= w0 and _safe_int(p["start0"]) <= w1
        ]
        if fine_prof and coarse_prof:
            f_lo = min(_safe_int(p["start0"]) for p in fine_prof)
            f_hi = max(_safe_int(p["end0"]) for p in fine_prof)
            prof = (
                [p for p in coarse_prof if _safe_int(p["end0"]) < f_lo]
                + fine_prof
                + [p for p in coarse_prof if _safe_int(p["start0"]) > f_hi]
            )
        else:
            prof = fine_prof or coarse_prof
        score_pts = []
        fit_pts = []
        sc_min, sc_max = 0.0, 1.0
        if prof:
            st_p = max(1, len(prof) // 180)
            sub_p = prof[::st_p][:200]
            raw_sc = [
                _safe_float(p.get("active_score") or p.get("score") or p.get("redundancy"), 0.0)
                for p in sub_p
            ]
            fit_sc = [
                _safe_float(p.get("segment_mean") or p.get("smoothed_score") or p.get("active_score") or p.get("score"), 0.0)
                for p in sub_p
            ]
            all_sc = raw_sc + fit_sc
            sc_min = float(min(all_sc, default=0.0))
            sc_max = float(max(all_sc, default=1.0))
            rng_sc = max(sc_max - sc_min, 1e-6)
            for p, rv, fv in zip(sub_p, raw_sc, fit_sc):
                mid_bp = 0.5 * (_safe_float(p["start0"]) + _safe_float(p["end0"]))
                u = min(1.0, max(0.0, (mid_bp - w0) / win_span))
                score_pts.append([round(u, 4), round((rv - sc_min) / rng_sc, 4)])
                fit_pts.append([round(u, 4), round((fv - sc_min) / rng_sc, 4)])
            if score_pts and score_pts[0][0] > 0.02:
                score_pts.insert(0, [0.0, score_pts[0][1]])
                fit_pts.insert(0, [0.0, fit_pts[0][1]])
            if score_pts and score_pts[-1][0] < 0.98:
                score_pts.append([1.0, score_pts[-1][1]])
                fit_pts.append([1.0, fit_pts[-1][1]])

        # Panel C (Fig. 1F): Zoomed 360-column subfamily repeat barcode across [c0, c1]
        atoms_k = per_core_atoms.get(k0, [])
        loc_rank_map, loc_legend = _rank_clusters(atoms_k)
        core_segs = _compress_barcode_segments(atoms_k, c0, c1, core_span, c0, n_bins=360, rank_map=loc_rank_map)

        # Panel D (Fig. 1G): Individual repeat atom scatter + running weighted median & [25%, 75%] IQR ribbon
        atom_dots = []
        if atoms_k:
            stride = max(1, len(atoms_k) // 320)
            for a in atoms_k[::stride][:340]:
                mid_u = min(1.0, max(0.0, (0.5 * (a["start0"] + a["end0"]) - c0) / core_span))
                djc_c = min(0.14, max(0.0, a["div_jc"]))
                rad = round(min(4.0, max(1.3, np.sqrt(max(a["bp"], 150) / 800.0))), 2)
                cls = a["cluster"] or a["channel"]
                slot = loc_rank_map.get(cls, 0 if a["channel"] == "SAT" else 3)
                atom_dots.append([round(mid_u, 4), round(djc_c, 4), rad, slot])

        n_grid = 48
        djc_grid = []
        if atoms_k:
            mids_u = np.array([(0.5 * (a["start0"] + a["end0"]) - c0) / core_span for a in atoms_k], dtype=np.float64)
            djcs_v = np.array([min(0.14, max(0.0, a["div_jc"])) for a in atoms_k], dtype=np.float64)
            bps_w = np.array([max(1.0, float(a["bp"])) for a in atoms_k], dtype=np.float64)
            half_win = 0.045
            for gi in range(n_grid):
                gu = (gi + 0.5) / n_grid
                msk = np.abs(mids_u - gu) <= half_win
                if msk.sum() < 3:
                    msk = np.abs(mids_u - gu) <= 0.09
                if msk.any():
                    lo, md, hi = _weighted_quantiles(djcs_v[msk], bps_w[msk])
                    if md is not None:
                        djc_grid.append([round(gu, 4), round(md, 4), round(lo, 4), round(hi, 4)])

        max_d_val = max(
            [pt[3] for pt in djc_grid] + [d[1] for d in atom_dots] + [0.08],
        )

        locus_portrait_list.append({
            "key": k_str,
            "chrom": disp_lbl,
            "label": f"{r0['sample']} {r0['chrom']}",
            "win_start_mb": round(w0 / 1e6, 3),
            "win_end_mb": round(w1 / 1e6, 3),
            "start_mb": round(c0 / 1e6, 3),
            "end_mb": round(c1 / 1e6, 3),
            "core_mb": round(core_span / 1e6, 3),
            "core_u0": core_u0,
            "core_u1": core_u1,
            "mode": ref_r.get("selected_mode", "auto"),
            "snr": round(_safe_float(ref_r.get("snr"), 0.0), 2),
            "selfsim_n": loc_cache.get("n_bins", 240),
            "win_kb": loc_cache.get("win_kb", 20),
            "selfsim_vmax": loc_cache.get("selfsim_vmax", 0.28),
            "selfsim_b64": loc_cache.get("selfsim_b64", ""),
            "score_pts": score_pts,
            "fit_pts": fit_pts,
            "score_min": round(sc_min, 2),
            "score_max": round(sc_max, 2),
            "segments": core_segs,
            "legend": loc_legend,
            "atom_dots": atom_dots,
            "djc_grid": djc_grid,
            "max_djc": round(min(0.14, max(0.06, max_d_val)), 3),
        })
    locus_portrait = locus_portrait_list[0] if locus_portrait_list else None

    # Figure 5: Unnormalized 28-bin Physical Divergence Landscape + Panel B Summary (Manuscript plot.py fig1)
    summary_bars_all = []
    for row in atom_summary[:16]:
        key = (row["sample"], row["chrom"])
        disp_lbl = f"{row['sample']}/{row['chrom']}" if multi_sample else row["chrom"]
        ats = per_core_atoms.get(key, [])
        t_bp = sum(a["bp"] for a in ats)
        y_bp = sum(a["bp"] for a in ats if a["div_jc"] <= 0.03)
        _, m_d, _ = _weighted_quantiles([a["div_jc"] for a in ats], [a["bp"] for a in ats]) if ats else (None, 0.0, None)
        cls_cnt = Counter()
        for a in ats:
            cls_cnt[a["cluster"] or a["channel"]] += a["bp"]
        dom_c = cls_cnt.most_common(1)[0][0] if cls_cnt else "—"
        summary_bars_all.append({
            "chrom": disp_lbl,
            "young_pct": round((y_bp / t_bp * 100.0) if t_bp > 0 else 0.0, 1),
            "median_djc": round(m_d or 0.0, 3),
            "dom_cluster": dom_c,
        })

    div_hist_all = _build_div_hist_entry(all_atoms, "ALL", "All Chromosomes", rank_map=global_rank_map, summary_bars=summary_bars_all)
    div_hist_list = []
    if len(atom_summary) > 1:
        div_hist_list.append(div_hist_all)
    for row in atom_summary[:24]:
        key = (row["sample"], row["chrom"])
        disp_lbl = f"{row['sample']}/{row['chrom']}" if multi_sample else row["chrom"]
        div_hist_list.append(
            _build_div_hist_entry(
                per_core_atoms.get(key, []),
                disp_lbl,
                f"{row['sample']} {row['chrom']}",
                rank_map=global_rank_map,
                summary_bars=summary_bars_all,
            )
        )

    # Figure 6: 2-Panel Center-to-Edge Spatial Divergence Gradient & Composition (Manuscript plot.py fig5)
    onion_all = _build_onion_entry(atom_summary, per_core_atoms, "ALL", "All Chromosomes")
    onion_2d_list = []
    if len(atom_summary) > 1:
        onion_2d_list.append(onion_all)
    for row in atom_summary[:24]:
        disp_lbl = f"{row['sample']}/{row['chrom']}" if multi_sample else row["chrom"]
        onion_2d_list.append(_build_onion_entry([row], per_core_atoms, disp_lbl, f"{row['sample']} {row['chrom']}"))

    # Figure 7 & 8: Comparative Pan-Centromere Synteny & Turnover Flux (for Cross-Species / Pangenome cohorts)
    mass_unit = div_hist_all["unit"]
    use_kb = mass_unit == "kb"
    ordered_keys = [(r["sample"], r["chrom"]) for r in atom_summary]
    synteny_ribbons = _compute_core_synteny_links(outdir / "core_manifest.tsv", ordered_keys, sequence_cache=sequence_cache)

    synteny_groups = []
    by_homolog: dict[str, list[tuple[dict, dict]]] = defaultdict(list)
    for tr_row, bc_tr in zip(atom_summary[:24], barcode_tracks):
        by_homolog[tr_row["chrom"]].append((tr_row, bc_tr))
    if multi_sample and len(by_homolog) > 1:
        for ch_name, pairs_list in by_homolog.items():
            if len(pairs_list) >= 2:
                h_keys = [(r["sample"], r["chrom"]) for r, _ in pairs_list[:8]]
                h_tracks = []
                h_max_bp = max((_safe_int(r["end0"]) - _safe_int(r["start0"]) for r, _ in pairs_list[:8]), default=1)
                for r, bc_orig in pairs_list[:8]:
                    c0, c1 = _safe_int(r["start0"]), _safe_int(r["end0"])
                    ats_h = per_core_atoms.get((r["sample"], r["chrom"]), [])
                    h_tracks.append({
                        "chrom": ch_name,
                        "label": r["sample"],
                        "span_frac": round(max(1, c1 - c0) / h_max_bp, 4),
                        "core_mb": round(max(1, c1 - c0) / 1e6, 3),
                        "unit_segments": _compress_barcode_segments(ats_h, c0, c1, max(1, c1 - c0), c0, n_bins=260, rank_map=global_rank_map),
                        "spark_sat": bc_orig.get("spark_sat", []),
                        "spark_rep": bc_orig.get("spark_rep", []),
                    })
                synteny_groups.append({
                    "chrom": ch_name,
                    "label": ch_name,
                    "max_core_mb": round(h_max_bp / 1e6, 3),
                    "tracks": h_tracks,
                    "ribbons": _compute_core_synteny_links(outdir / "core_manifest.tsv", h_keys, sequence_cache=sequence_cache),
                })

    turnover_rows = []
    turnover_by_chrom: dict[str, list[dict]] = defaultdict(list)
    if (comp_dir / "turnover_by_sample.tsv").is_file():
        for tr in read_tsv(comp_dir / "turnover_by_sample.tsv"):
            lbl = f"{tr['sample']}/{tr['chrom']}" if (multi_sample and len(by_homolog) > 1) else (tr["sample"] if multi_sample else tr["chrom"])
            lost_mb = _safe_float(tr.get("Destruction_Mb", tr.get("Unmatched_Source_Mb")), 0.0)
            gained_mb = _safe_float(tr.get("Creation_Mb", tr.get("Unmatched_Target_Mb")), 0.0)
            matched_mb = _safe_float(tr.get("Transported_Mb", tr.get("Matched_Mb")), 0.0)
            scale = 1000.0 if use_kb else 1.0
            rec_tv = {
                "chrom": tr["chrom"],
                "label": lbl,
                "sample_label": tr["sample"],
                "lost": round(lost_mb * scale, 3),
                "gained": round(gained_mb * scale, 3),
                "matched": round(matched_mb * scale, 3),
                "net": round((gained_mb - lost_mb) * scale, 3),
            }
            if len(turnover_rows) < 12:
                turnover_rows.append(rec_tv)
            turnover_by_chrom[tr["chrom"]].append({**rec_tv, "label": tr["sample"] if multi_sample else tr["chrom"]})

    pair_dots = []
    corr_r = None
    if (comp_dir / "mantel_pairs.tsv").is_file():
        mpairs = read_tsv(comp_dir / "mantel_pairs.tsv")
        for mp in mpairs[:60]:
            pair_dots.append({
                "chrom": mp.get("chrom", ""),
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
        for p, x, y in zip(pws[:60], xs[:60], ys[:60]):
            pair_dots.append({
                "chrom": p.get("chrom_a", "") if p.get("chrom_a") == p.get("chrom_b") else "",
                "x": round(x, 4),
                "y": round(y, 4),
            })
        if len(xs) >= 2 and np.std(xs) > 0 and np.std(ys) > 0:
            corr_r = round(float(np.corrcoef(xs, ys)[0, 1]), 3)

    turnover_groups = []
    if multi_sample and len(turnover_by_chrom) > 1:
        turnover_groups.append({
            "chrom": "ALL",
            "unit": mass_unit,
            "rows": turnover_rows,
            "pair_dots": pair_dots,
            "corr_r": corr_r,
        })
        for ch_name, ch_rows in turnover_by_chrom.items():
            if len(ch_rows) >= 2:
                ch_dots = [d for d in pair_dots if d.get("chrom") == ch_name] or pair_dots
                turnover_groups.append({
                    "chrom": ch_name,
                    "unit": mass_unit,
                    "rows": ch_rows[:12],
                    "pair_dots": ch_dots,
                    "corr_r": corr_r,
                })

    cli_figures = _collect_cli_figures(outdir / "plot", atom_summary or refine_rows, multi_sample)

    return {
        "n_cores": len(atom_summary),
        "n_samples": len(unique_samples),
        "mass_unit": mass_unit,
        "max_core_mb": round(max_core_bp / 1e6, 3),
        "global_legend": global_legend,
        "cli_figures": cli_figures,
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
        "spacing_list": spacing_list,
        "barcodes": barcode_tracks,
        "barcode_detail_list": barcode_detail_list,
        "div_hist": div_hist_all,
        "div_hist_list": div_hist_list,
        "onion_2d": onion_all,
        "onion_2d_list": onion_2d_list,
        "synteny": {
            "tracks": barcode_tracks[:6],
            "ribbons": synteny_ribbons,
        },
        "synteny_groups": synteny_groups,
        "turnover": {
            "unit": mass_unit,
            "rows": turnover_rows,
            "pair_dots": pair_dots,
            "corr_r": corr_r,
        },
        "turnover_groups": turnover_groups,
    }
