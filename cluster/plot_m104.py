## Make three M104 plots from the saved data and optical images.
# Optical images from Legacy Surveys DR10. Cluster positions from Fahrion et al.
# (2025), Table D.1. X-ray positions from CSC 2.2.

import json
import os

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

folder = os.path.dirname(os.path.abspath(__file__))
study_folder = os.path.join(os.path.dirname(folder), "projects", "m104")
images = os.path.join(study_folder, "images")
plots = os.path.join(study_folder, "plots")
os.makedirs(plots, exist_ok=True)
with open(os.path.join(images, "m104-analysis.json"), encoding="utf-8") as handle:
    data = json.load(handle)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.titlesize": 12, "axes.titleweight": "normal",
    "axes.labelcolor": "black", "axes.edgecolor": "black",
    "xtick.color": "black", "ytick.color": "black",
    "xtick.direction": "in", "ytick.direction": "in", "axes.grid": False
})

blue = "#72bdd7"
gold = "#e5cd79"
pink = "#dc9fba"
outline = {
    407: ("#6fefd4", "-"),
    1586: ("#d4bbff", (0, (5, 2.5))),
    9532: ("#ffb379", "-"),
    9533: ("#b6ceff", (0, (2, 1.4)))
}
labels = {
    407: ((6.0, -5.9), (2.5, -2.5), "left"),
    1586: ((11.1, -20.2), (6.4, -18.0), "left"),
    9532: ((-21.9, -14.7), (-13.8, -13.0), "left"),
    9533: ((19.7, 13.1), (13.0, 9.5), "right")
}



def image_and_wcs(name, white=1.6):
    """Read the optical bands and their sky-coordinate mapping."""
    raw, header = fits.getdata(os.path.join(images, name), header=True)
    bands = np.maximum(np.nan_to_num(raw[[2, 1, 0]]), 0)
    bands /= np.array([2.1, 1.45, 1.0], dtype=np.float32)[:, None, None]
    mean = bands.mean(axis=0)
    stretch = np.arcsinh(mean / 0.007) / np.arcsinh(white / 0.007)
    bands = 0.72 * bands + 0.28 * mean
    rgb = bands * (stretch / np.maximum(mean, 1e-6))
    return np.clip(np.moveaxis(rgb, 0, -1), 0, 1), WCS(header, naxis=2)


def pixels_as_offsets(wcs, coords, arcsec=False):
    """Convert sky coordinates to offsets from the image centre."""
    pix = np.array(wcs.world_to_pixel_values(coords[..., 0], coords[..., 1]))
    scale = np.abs(wcs.wcs.cd.diagonal()) * (3600 if arcsec else 60)
    center = wcs.wcs.crpix - 1
    if pix.ndim == 2:
        scale = scale[:, None]
        center = center[:, None]
    return ((pix - center) * scale).T


def backdrop(ax, rgb, wcs, arcsec=False, offset=(0, 0)):
    """Draw the optical image on the offset axes."""
    height, width = rgb.shape[:2]
    dx, dy = np.abs(wcs.wcs.cd.diagonal()) * (3600 if arcsec else 60)
    cx, cy = wcs.wcs.crpix - 0.5
    x0, y0 = offset
    extent = (-cx * dx - x0, (width - cx) * dx - x0,
              -cy * dy - y0, (height - cy) * dy - y0)
    ax.imshow(rgb, extent=extent, origin="lower", interpolation="bilinear")


def label(ax, text, point, position, color, align="left", size=10, weight="normal"):
    """Label a plotted position with a short connecting line."""
    ax.annotate(text, xy=point, xytext=position, color=color,
                ha=align, va="center", fontsize=size, fontweight=weight,
                arrowprops=dict(arrowstyle="-", color=color, lw=0.85, shrinkA=3, shrinkB=3),
                zorder=10)


def circle(ax, wcs, item, radius, arcsec=False, offset=(0, 0)):
    """Draw an angular search circle at the cluster coordinates."""
    center = SkyCoord(item["ra_deg"], item["dec_deg"], unit="deg")
    coord = center.directional_offset_by(np.linspace(0, 360, 361) * u.deg, radius)
    pts = pixels_as_offsets(wcs, np.column_stack((coord.ra.deg, coord.dec.deg)), arcsec)
    x, y = (pts - offset).T
    ax.plot(x, y, color=pink, lw=1, ls=(0, (4, 3)), zorder=4)


def outline_segments(wcs):
    """Convert the observation footprints into plot coordinates."""
    xy = {}
    for record in data["footprints"]:
        oid = record["obsid"]
        if oid in outline:
            coords = np.asarray(record["vertices"])
            closed = np.vstack((coords, coords[0]))
            xy.setdefault(oid, []).append(pixels_as_offsets(wcs, closed))
    return xy


def closest_point(polygons, xy):
    """Find the nearest point on the observation outlines."""
    start = np.concatenate([part[:-1] for part in polygons])
    side = np.concatenate([np.diff(part, axis=0) for part in polygons])
    length = np.sum(side**2, axis=1)
    pos = np.sum((xy - start) * side, axis=1) / np.maximum(length, 1e-16)
    candidates = start + np.clip(pos, 0, 1)[:, None] * side
    return candidates[np.argmin(np.sum((candidates - xy)**2, axis=1))]


def plot_clusters(ax, wcs, marker_scale=1):
    """Plot candidate matches, covered clusters and uncovered clusters."""
    xy = pixels_as_offsets(wcs, np.array([(p["ra_deg"], p["dec_deg"]) for p in data["clusters"]]))
    matched = np.array([bool(p["csc_source_ids"]) for p in data["clusters"]])
    covered = np.array([bool(p["center_obsids"]) for p in data["clusters"]])
    assert np.all(covered[matched])
    outside = ~covered
    other = covered & ~matched

    other_points = ax.scatter(*xy[other].T, s=9 * marker_scale, marker="o", color=blue,edgecolors="#10364b", lw=0.28, alpha=0.9, zorder=5, label="Other covered clusters")
    outside_points = ax.scatter(*xy[outside].T, s=32 * marker_scale, marker="o",facecolors="none", edgecolors=pink, lw=0.95, zorder=5, label="Outside Chandra")
    matched_points = ax.scatter(*xy[matched].T, s=24 * marker_scale, marker="s",color=gold, edgecolors="#352718", lw=0.45, zorder=6, label="X-ray candidate")
    return matched_points, other_points, outside_points


rgb, wcs = image_and_wcs("m104-optical-dr10.fits")
core, core_wcs = image_and_wcs("m104-core-dr10.fits")
rows = {p["target"].split()[-1]: p for p in data["clusters"]}

## Full field
fig, wide = plt.subplots(figsize=(8, 8.2))
fig.subplots_adjust(left=0.12, right=0.96, bottom=0.12, top=0.94)

backdrop(wide, rgb, wcs)
xy_outlines = outline_segments(wcs)
for oid, polygons in xy_outlines.items():
    color, line = outline[oid]
    for polygon in polygons:
        wide.plot(*polygon.T, color=color, ls=line, lw=0.8, alpha=0.68, zorder=3)
    position, near, align = labels[oid]
    label(wide, f"ObsID {oid}", closest_point(polygons, near), position,color, align, size=9)

matched_points, other_points, outside_points = plot_clusters(wide, wcs)
outside = rows["020"]
outside_xy = pixels_as_offsets(wcs, np.array([outside["ra_deg"], outside["dec_deg"]]))
edge_xy = closest_point(xy_outlines[outside["nearest_obsid"]], outside_xy)
wide.plot([outside_xy[0], edge_xy[0]], [outside_xy[1], edge_xy[1]],color=pink, lw=0.85, ls=(0, (3, 2)), zorder=5)
label(wide, f"GC 020\n{outside['nearest_footprint_arcmin']:.2f}′ to edge",outside_xy, (1.0, 20.9), pink)

other = rows["403"]
other_xy = pixels_as_offsets(wcs, np.array([other["ra_deg"], other["dec_deg"]]))
circle(wide, wcs, other, 10 * u.arcmin)
label(wide, "GC 403\n10′ search circle", other_xy, (19.8, -4.7), pink, "right")
wide.set(xlim=(-23.9, 23.9), ylim=(-23.9, 23.9),xticks=(-20, -10, 0, 10, 20), yticks=(-20, -10, 0, 10, 20),xlabel="West offset from M104 ~ arcmin", ylabel="North offset from M104 ~ arcmin")
wide.set_title("M104 globular clusters and Chandra observations", pad=10)

handles = [matched_points, other_points, outside_points]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.54, 0.015),ncol=3, frameon=False, fontsize=9, columnspacing=1.2,handletextpad=0.5)
output = os.path.join(plots, "m104-full-field.png")
fig.savefig(output, dpi=300)
plt.close(fig)
print("Saved", output)

## Central region
fig, zoom = plt.subplots(figsize=(7, 7.2))
fig.subplots_adjust(left=0.12, right=0.96, bottom=0.12, top=0.94)
backdrop(zoom, core, core_wcs)
matched_points, other_points, outside_points = plot_clusters(zoom, core_wcs, 0.9)
item = rows["115"]
rq = np.array([item["ra_deg"], item["dec_deg"]])
zoom_center = pixels_as_offsets(core_wcs, rq)
label(zoom, "GC 115", zoom_center, (2.8, 2.7), "#fff0c5")
zoom.set(xlim=(-6, 6), ylim=(-6, 6), xticks=(-6, -3, 0, 3, 6), yticks=(-6, -3, 0, 3, 6),xlabel="West offset ~ arcmin", ylabel="North offset ~ arcmin")
zoom.set_title("M104 central region (12′ × 12′)", pad=10)
fig.legend(handles=[matched_points, other_points], labels=["X-ray candidate", "Other clusters"],loc="lower center", bbox_to_anchor=(0.54, 0.015),ncol=2, frameon=False, fontsize=9, columnspacing=1.3, handletextpad=0.5)
output = os.path.join(plots, "m104-central-region.png")
fig.savefig(output, dpi=300)
plt.close(fig)
print("Saved", output)

## Close-up of GC 115
fig, detail = plt.subplots(figsize=(6.5, 6.5))
fig.subplots_adjust(left=0.13, right=0.96, bottom=0.11, top=0.94)
center_arcsec = pixels_as_offsets(core_wcs, rq, arcsec=True)
backdrop(detail, 0.44 * core, core_wcs, arcsec=True, offset=center_arcsec)
circle(detail, core_wcs, item, 5 * u.arcsec, arcsec=True, offset=center_arcsec)
detail.scatter(0, 0, s=45, color=gold, marker="o",edgecolors="#352718", lw=0.6, zorder=6)
label(detail, "GC 115", (0, 0), (1.4, -1.3), gold, size=10)
drawn = set()
for source in data["sources"]:
    if source["target"] != item["target"] or source["source_id"] in drawn:
        continue
    drawn.add(source["source_id"])
    xy = np.array([source["source_ra_deg"], source["source_dec_deg"]])
    point = pixels_as_offsets(core_wcs, xy, arcsec=True) - center_arcsec
    detail.scatter(*point, marker="s", color="white", s=32,edgecolors="#333333", lw=0.6, zorder=7)
    label_pos = (1.75, 2.45) if source["separation_arcsec"] < 1 else (-5.15, -2.45)
    label(detail, f"CSC {source['separation_arcsec']:.2f}″",point, label_pos, "#ffffff", size=9)
assert len(drawn) == 2
detail.text(-6.9, 6.5, "5″ match radius", color="white", fontsize=10)
detail.set(xlim=(-7.5, 7.5), ylim=(-7.5, 7.5), xticks=(-6, -3, 0, 3, 6), yticks=(-6, -3, 0, 3, 6), xlabel="West offset ~ arcsec", ylabel="North offset ~ arcsec ")
detail.set_title("M104 GC 115 and nearby X-ray sources", pad=10)
output = os.path.join(plots, "m104-gc115-detail.png")
fig.savefig(output, dpi=300)
plt.close(fig)
print("Saved", output)
