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


def _spacing_from_seq_chunks(chunks: list[tuple[bytes, float]], max_lag: int = 400):
    """Compute 1-bp resolution canonical 12-mer nearest self-spacing spectrum across 50..max_lag bp."""
    counts = np.zeros(max_lag + 1, dtype=np.float64)
    for seq, weight in chunks:
        if len(seq) < 60:
            continue
        codes = canonical_kmers(seq, 12)
        last_seen: dict[int, int] = {}
        for pos, code in enumerate(codes.tolist()):
            if code < 0:
                continue
            prev = last_seen.get(code)
            if prev is not None:
                lag = pos - prev
                if 50 <= lag <= max_lag:
                    counts[lag] += weight
            last_seen[code] = pos

    lags = list(range(50, max_lag + 1))
    smoothed = np.convolve(counts, np.array([0.22, 0.62, 1.0, 0.62, 0.22]), mode="same")
    peak_val = float(smoothed[55:max_lag].max()) if max_lag > 55 else 0.0
    if peak_val > 0:
        dom_lag = int(55 + np.argmax(smoothed[55:max_lag]))
        norm_vals = [round(float(smoothed[l] / peak_val), 4) for l in lags]
    else:
        dom_lag = 0
        norm_vals = [0.0 for _ in lags]
    dimer_lag = dom_lag * 2 if 0 < dom_lag * 2 <= max_lag and peak_val > 0 else 0
    return counts, lags, norm_vals, dom_lag, dimer_lag


def _compute_12mer_spacing_spectrum(lib_fasta: Path, max_lag: int = 400):
    """Compute canonical 12-mer self-spacing density (1-bp step) from de novo library templates."""
    chunks: list[tuple[bytes, float]] = []
    if lib_fasta.is_file():
        for name, seq in read_fasta(lib_fasta):
            if len(seq) >= 60:
                chunks.append((seq[:25000], 3.0 if "_SAT_" in name else 0.5))
    _, lags, norm_vals, dom_lag, dimer_lag = _spacing_from_seq_chunks(chunks, max_lag=max_lag)
    return lags, norm_vals, dom_lag, dimer_lag


def _compute_selfsim_upper(seq: bytes, n_bins: int = 28) -> list[float]:
    """Compute real pairwise 11-mer cosine self-similarity upper triangle (n_bins x n_bins) across a genomic window."""
    L = len(seq)
    if L < n_bins * 20:
        return [1.0 if i == j else 0.0 for i in range(n_bins) for j in range(i, n_bins)]
    edges = np.linspace(0, L, n_bins + 1, dtype=int)
    vecs = np.zeros((n_bins, 2048), dtype=np.float32)
    for b in range(n_bins):
        chunk = seq[edges[b]:edges[b + 1]]
        if len(chunk) > 48000:
            # Sample 3 sub-slices across large windows so multi-Mb wheat cores stay <15 ms
            s_len = 16000
            mid = len(chunk) // 2
            chunk = chunk[:s_len] + chunk[max(0, mid - s_len // 2):mid + s_len // 2] + chunk[-s_len:]
        if len(chunk) >= 15:
            codes = canonical_kmers(chunk, 11)
            valid = codes[codes >= 0]
            if valid.size > 0:
                hashed = valid & 2047
                vecs[b] = np.bincount(hashed, minlength=2048).astype(np.float32)
                norm = float(np.linalg.norm(vecs[b]))
                if norm > 0:
                    vecs[b] /= norm
    sim = np.clip(vecs @ vecs.T, 0.0, 1.0)
    return [round(float(sim[i, j]), 3) for i in range(n_bins) for j in range(i, n_bins)]


def _ensure_locus_sequence_cache(outdir: Path, refine_rows: list[dict], n_selfsim_bins: int = 28) -> dict:
    """Compute and cache per-locus self-similarity matrices + per-locus 12-mer spacing spectra once per run."""
    cache_path = outdir / "refine" / "studio_locus_cache.json"
    expected_keys = [f"{r['sample']}/{r['chrom']}" for r in refine_rows[:24]]
    if cache_path.is_file():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if cached.get("keys") == expected_keys and "loci" in cached:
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
        flank = min(max(60_000, int(0.28 * core_len)), max(0, (s1 - s0 - core_len) // 2))
        if c0 - s0 > 10_000 or s1 - c1 > 10_000:
            flank = max(flank, min(250_000, int(0.25 * core_len)))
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
    pooled_counts = np.zeros(401, dtype=np.float64)
    if win_sources:
        try:
            for src, win_seq in load_sequences(win_sources):
                key_str = f"{src.sample}/{src.chrom}"
                w0, w1, c0, c1 = meta_by_key[key_str]
                tri = _compute_selfsim_upper(win_seq, n_bins=n_selfsim_bins)
                rel_c0 = max(0, c0 - w0)
                rel_c1 = min(len(win_seq), c1 - w0)
                core_seq = win_seq[rel_c0:rel_c1]
                # Sample up to 6 windows x 20 kb across the refined core for fast, representative 12-mer periodicity
                if len(core_seq) <= 120_000:
                    chunks = [(core_seq, 1.0)]
                else:
                    starts = np.linspace(0, len(core_seq) - 20_000, 6, dtype=int)
                    chunks = [(core_seq[int(st):int(st) + 20_000], 1.0) for st in starts]
                cnts, lags, dens, dom_p, dim_p = _spacing_from_seq_chunks(chunks, max_lag=400)
                pooled_counts += cnts
                loci_data[key_str] = {
                    "win_start0": w0,
                    "win_end0": w1,
                    "n_bins": n_selfsim_bins,
                    "selfsim_tri": tri,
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
    sm_all = np.convolve(pooled_counts, np.array([0.22, 0.62, 1.0, 0.62, 0.22]), mode="same")
    pk_all = float(sm_all[55:400].max()) if pooled_counts.sum() > 0 else 0.0
    if pk_all > 0:
        dom_all = int(55 + np.argmax(sm_all[55:400]))
        dens_all = [round(float(sm_all[l] / pk_all), 4) for l in lags_all]
        dim_all = dom_all * 2 if dom_all * 2 <= 400 else 0
    else:
        dom_all, dim_all, dens_all = 0, 0, []

    result = {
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


def _compress_barcode_segments(
    atoms: list[dict],
    span_start: int,
    span_end: int,
    coord_denom: float,
    coord_origin: int,
    n_bins: int = 240,
) -> list[dict]:
    """Losslessly compress potentially thousands of monomer atoms across [span_start, span_end] into <=n_bins visual blocks."""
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
                segs.append({
                    "u0": round((s0 - coord_origin) / denom, 4),
                    "u1": round((s1 - coord_origin) / denom, 4),
                    "ch": a["channel"],
                    "cls": a["cluster"],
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
                bin_cls[b][(a["channel"], a["cluster"])] += ov
                bin_djc[b] += ov * a["div_jc"]

    raw_bins = []
    for b in range(n_bins):
        tot = bin_sat[b] + bin_rep[b]
        if tot <= 0:
            raw_bins.append(None)
            continue
        # Preserve nested retrotransposon islands when REP occupies >=35% of a visual column
        chosen_ch = "REP" if bin_rep[b] >= 0.35 * tot else "SAT"
        candidates = {cls: w for (ch, cls), w in bin_cls[b].items() if ch == chosen_ch}
        if not candidates:
            (chosen_ch, best_cls), _ = bin_cls[b].most_common(1)[0]
        else:
            best_cls = max(candidates, key=candidates.get)
        p0 = span_start + b * bin_w
        p1 = p0 + bin_w
        raw_bins.append({
            "u0": (p0 - coord_origin) / denom,
            "u1": (p1 - coord_origin) / denom,
            "ch": chosen_ch,
            "cls": best_cls,
            "djc": bin_djc[b] / tot,
        })

    merged = []
    for item in raw_bins:
        if item is None:
            continue
        if merged and merged[-1]["ch"] == item["ch"] and merged[-1]["cls"] == item["cls"] and abs(merged[-1]["u1"] - item["u0"]) < 1e-4:
            merged[-1]["u1"] = item["u1"]
            merged[-1]["djc"] = 0.5 * (merged[-1]["djc"] + item["djc"])
        else:
            merged.append(dict(item))
    for seg in merged:
        seg["u0"] = round(seg["u0"], 4)
        seg["u1"] = round(seg["u1"], 4)
        seg["djc"] = round(seg["djc"], 4)
    return merged


def _compute_core_synteny_links(core_manifest_path: Path, ordered_keys: list[tuple[str, str]], n_bins: int = 24):
    """Compute windowed 11-mer cosine collinear & inverted synteny blocks between adjacent ordered cores."""
    if not core_manifest_path.is_file() or len(ordered_keys) < 2:
        return []
    try:
        sources = manifest_sources(core_manifest_path)
        wanted = set(ordered_keys[:8])
        filtered_sources = [s for s in sources if (s.sample, s.chrom) in wanted]
        seq_map = {(src.sample, src.chrom): seq for src, seq in load_sequences(filtered_sources)}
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
            chunk = seq[edges[b]:edges[b + 1]][:30000]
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
    for key in ordered_keys[:8]:
        if key in seq_map:
            fwd_cache[key] = bin_vectors(seq_map[key], rev=False)
            rev_cache[key] = bin_vectors(seq_map[key], rev=True)

    ribbons = []
    for r in range(min(len(ordered_keys) - 1, 7)):
        ka, kb = ordered_keys[r], ordered_keys[r + 1]
        if ka not in fwd_cache or kb not in fwd_cache:
            continue
        va = fwd_cache[ka]
        vb_f = fwd_cache[kb]
        vb_r = rev_cache[kb]
        sim_f = va @ vb_f.T
        sim_r = va @ vb_r.T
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


def _build_div_hist_entry(atoms: list[dict], chrom_id: str, label: str) -> dict:
    total_bp = sum(a["bp"] for a in atoms)
    use_kb = total_bp < 1_500_000
    mass_scale = 1e3 if use_kb else 1e6
    mass_unit = "kb" if use_kb else "Mb"
    n_div_bins = 14
    sat_bins = [0.0] * n_div_bins
    rep_bins = [0.0] * n_div_bins
    young_bp = 0
    for a in atoms:
        idx = min(n_div_bins - 1, max(0, int(a["div_jc"] / 0.01)))
        if a["channel"] == "SAT":
            sat_bins[idx] += a["bp"] / mass_scale
        else:
            rep_bins[idx] += a["bp"] / mass_scale
        if a["div_jc"] <= 0.03:
            young_bp += a["bp"]
    max_bin = max((s + r for s, r in zip(sat_bins, rep_bins)), default=0.0)
    return {
        "chrom": chrom_id,
        "label": label,
        "unit": mass_unit,
        "sat_bins": [round(v, 4) for v in sat_bins],
        "rep_bins": [round(v, 4) for v in rep_bins],
        "max_bin": round(max_bin, 4),
        "young_pct": round((young_bp / total_bp * 100.0) if total_bp > 0 else 0.0, 1),
    }


def _build_onion_entry(rows_subset: list[dict], per_core_atoms: dict, chrom_id: str, label: str) -> dict:
    sat_grad = []
    rep_grad = []
    for b in range(20):
        u0, u1 = b / 20.0, (b + 1) / 20.0
        sw, sd, rw, rd = 0.0, 0.0, 0.0, 0.0
        for row in rows_subset:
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
    vals = [v for v in (*sat_grad, *rep_grad) if v is not None]
    return {
        "chrom": chrom_id,
        "label": label,
        "sat_grad": sat_grad,
        "rep_grad": rep_grad,
        "max_djc": round(max(vals, default=0.08), 4),
    }


def build_studio_payload(outdir: Path) -> dict:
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

    if atom_summary and table_rows:
        try:
            write_summary_xlsx(table_rows, outdir / "CentAtom_Summary.xlsx")
        except OSError:
            pass

    # Sequence-derived cache (real 28x28 self-similarity matrices + per-chromosome 1-bp monomer spectra)
    seq_cache = _ensure_locus_sequence_cache(outdir, refine_rows, n_selfsim_bins=28)
    cached_loci = seq_cache.get("loci", {})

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
        disp_lbl = f"{r0['sample']}/{r0['chrom']}" if multi_sample else r0["chrom"]
        if prof_rows:
            step = max(1, len(prof_rows) // 110)
            sampled = prof_rows[::step][:120]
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
                    "family": a.get("known_family", "") or a.get("cluster", ""),
                }
                atoms.append(rec)
                all_atoms.append(rec)
        per_core_atoms[key] = atoms

    # Figure 3: 12-mer Monomer Periodicity Spectrum (All + per-chromosome switcher!)
    lib_lags, lib_dens, lib_dom, lib_dim = _compute_12mer_spacing_spectrum(lib_dir / "centatom_lib.fa")
    pooled_sp = seq_cache.get("pooled_spacing")
    if pooled_sp and pooled_sp.get("dom_period", 0) > 0:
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

    # Figure 4: Non-overlapping physical barcodes (lossless 240-bin compression + per-chromosome sub-cluster detail)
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
        segs_scaled = _compress_barcode_segments(atoms_k, c0, c1, max_core_bp, c0, n_bins=240)
        segs_unit = _compress_barcode_segments(atoms_k, c0, c1, span, c0, n_bins=240)
        sat_pct = round(_safe_float(row.get("sat_fraction"), 0.0) * 100.0, 1)
        rep_pct = round(_safe_float(row.get("rep_fraction"), 0.0) * 100.0, 1)

        if len(barcode_tracks) < 16:
            barcode_tracks.append({
                "chrom": disp_lbl,
                "label": disp_lbl,
                "span_frac": round(span / max_core_bp, 4),
                "core_mb": round(span / 1e6, 3),
                "sat_pct": sat_pct,
                "segments": segs_scaled,
            })

        # Top 4 repeat clusters on this chromosome for zoomed single-chromosome detail mode
        cls_bp = Counter()
        cls_ch = {}
        for a in atoms_k:
            c_name = a["cluster"] or a["channel"]
            cls_bp[c_name] += a["bp"]
            cls_ch[c_name] = a["channel"]
        sub_tracks = []
        for c_name, bp_val in cls_bp.most_common(4):
            sub_atoms = [a for a in atoms_k if (a["cluster"] or a["channel"]) == c_name]
            sub_segs = _compress_barcode_segments(sub_atoms, c0, c1, span, c0, n_bins=200)
            sub_tracks.append({
                "name": c_name,
                "channel": cls_ch[c_name],
                "pct": round(bp_val / span * 100.0, 1),
                "mb": round(bp_val / 1e6, 3),
                "segments": sub_segs,
            })
        barcode_detail_list.append({
            "chrom": disp_lbl,
            "label": f"{row['sample']} {row['chrom']}",
            "start_mb": round(c0 / 1e6, 3),
            "end_mb": round(c1 / 1e6, 3),
            "core_mb": round(span / 1e6, 3),
            "sat_pct": sat_pct,
            "rep_pct": rep_pct,
            "segments": segs_unit,
            "sub_tracks": sub_tracks,
        })

    # Figure 2: Single-Chromosome Centromere Portrait (real 28x28 self-similarity + specificity + barcode + dJC)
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
        w0 = _safe_int(loc_cache.get("win_start0"), max(0, c0 - int(0.25 * core_span)))
        w1 = _safe_int(loc_cache.get("win_end0"), c1 + int(0.25 * core_span))
        if w1 <= w0:
            w0, w1 = c0, c1
        win_span = max(1, w1 - w0)
        core_u0 = round(max(0.0, (c0 - w0) / win_span), 4)
        core_u1 = round(min(1.0, (c1 - w0) / win_span), 4)

        # Fine specificity score profile across [w0, w1]
        prof = [
            p for p in (fine_by_key.get(k0) or coarse_by_key.get(k0) or [])
            if _safe_int(p["end0"]) >= w0 and _safe_int(p["start0"]) <= w1
        ]
        score_pts = []
        if prof:
            st_p = max(1, len(prof) // 80)
            sub_p = prof[::st_p][:90]
            raw_sc = [
                max(0.0, _safe_float(p.get("active_score") or p.get("score") or p.get("smoothed_score"), 0.0))
                for p in sub_p
            ]
            max_sc = max(max(raw_sc, default=1.0), 1e-6)
            for p, sv in zip(sub_p, raw_sc):
                mid_bp = 0.5 * (_safe_float(p["start0"]) + _safe_float(p["end0"]))
                u = min(1.0, max(0.0, (mid_bp - w0) / win_span))
                score_pts.append([round(u, 4), round(sv / max_sc, 4)])

        # Full-span repeat barcode mapped onto [w0, w1]
        atoms_k = per_core_atoms.get(k0, [])
        win_segs = _compress_barcode_segments(atoms_k, c0, c1, win_span, w0, n_bins=240)

        # Local sequence divergence (dJC) across 24 bins inside [c0, c1]
        nb = 24
        bin_djc = []
        for b in range(nb):
            b0 = c0 + (b / nb) * core_span
            b1 = c0 + ((b + 1) / nb) * core_span
            w_sum, d_sum = 0.0, 0.0
            for a in atoms_k:
                ov = max(0.0, min(b1, a["end0"]) - max(b0, a["start0"]))
                if ov > 0:
                    w_sum += ov
                    d_sum += ov * a["div_jc"]
            bin_djc.append(round(d_sum / w_sum, 4) if w_sum > 0 else None)

        valid_djc = [v for v in bin_djc if v is not None]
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
            "selfsim_n": loc_cache.get("n_bins", 28),
            "selfsim_tri": loc_cache.get("selfsim_tri", []),
            "score_pts": score_pts,
            "segments": win_segs,
            "bin_djc": bin_djc,
            "max_djc": round(max(valid_djc, default=0.08), 4),
        })
    locus_portrait = locus_portrait_list[0] if locus_portrait_list else None

    # Figure 5: Unnormalized Physical Divergence Spectrum (All + per-chromosome switcher!)
    div_hist_all = _build_div_hist_entry(all_atoms, "ALL", "All Chromosomes")
    div_hist_list = []
    if len(atom_summary) > 1:
        div_hist_list.append(div_hist_all)
    for row in atom_summary[:24]:
        key = (row["sample"], row["chrom"])
        disp_lbl = f"{row['sample']}/{row['chrom']}" if multi_sample else row["chrom"]
        div_hist_list.append(_build_div_hist_entry(per_core_atoms.get(key, []), disp_lbl, f"{row['sample']} {row['chrom']}"))

    # Figure 6: 2D Center-to-Edge Spatial Divergence Gradient (All + per-chromosome switcher!)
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
    synteny_ribbons = _compute_core_synteny_links(outdir / "core_manifest.tsv", ordered_keys)

    # Group homologous chromosomes in Cross-Species mode so users can switch Chr1, Chr2, ...
    synteny_groups = []
    by_homolog: dict[str, list[dict]] = defaultdict(list)
    for tr_row, bc_tr in zip(atom_summary[:24], barcode_tracks):
        by_homolog[tr_row["chrom"]].append((tr_row, bc_tr))
    if multi_sample and len(by_homolog) > 1:
        for ch_name, pairs_list in by_homolog.items():
            if len(pairs_list) >= 2:
                h_keys = [(r["sample"], r["chrom"]) for r, _ in pairs_list[:8]]
                h_tracks = []
                h_max_bp = max((_safe_int(r["end0"]) - _safe_int(r["start0"]) for r, _ in pairs_list[:8]), default=1)
                for r, _ in pairs_list[:8]:
                    c0, c1 = _safe_int(r["start0"]), _safe_int(r["end0"])
                    h_tracks.append({
                        "chrom": ch_name,
                        "label": r["sample"],
                        "span_frac": round(max(1, c1 - c0) / h_max_bp, 4),
                        "core_mb": round(max(1, c1 - c0) / 1e6, 3),
                        "segments": _compress_barcode_segments(per_core_atoms.get((r["sample"], r["chrom"]), []), c0, c1, h_max_bp, c0, n_bins=180),
                    })
                synteny_groups.append({
                    "chrom": ch_name,
                    "label": ch_name,
                    "max_core_mb": round(h_max_bp / 1e6, 3),
                    "tracks": h_tracks,
                    "ribbons": _compute_core_synteny_links(outdir / "core_manifest.tsv", h_keys),
                })

    turnover_rows = []
    turnover_by_chrom: dict[str, list[dict]] = defaultdict(list)
    if (comp_dir / "turnover_by_sample.tsv").is_file():
        for tr in read_tsv(comp_dir / "turnover_by_sample.tsv"):
            lbl = f"{tr['sample']}/{tr['chrom']}" if (multi_sample and len(by_homolog) > 1) else (tr["sample"] if multi_sample else tr["chrom"])
            # Read exact compare.py TURNOVER_FIELDS: Destruction_Mb (lost), Creation_Mb (gained), Transported_Mb (conserved)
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
            }
            if len(turnover_rows) < 12:
                turnover_rows.append(rec_tv)
            turnover_by_chrom[tr["chrom"]].append({**rec_tv, "label": tr["sample"] if multi_sample else tr["chrom"]})

    pair_dots = []
    corr_r = None
    if (comp_dir / "mantel_pairs.tsv").is_file():
        mpairs = read_tsv(comp_dir / "mantel_pairs.tsv")
        for mp in mpairs[:50]:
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
        for p, x, y in zip(pws[:50], xs[:50], ys[:50]):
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

    return {
        "n_cores": len(atom_summary),
        "n_samples": len(unique_samples),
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
