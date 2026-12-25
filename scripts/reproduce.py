#!/usr/bin/env python3
"""
Reproduce the Figure 5 histology duplication check for:

  Scarano A, Crincoli V, Di Benedetto A, Cozzolino V, Lorusso F, Podaliri Vulpiani M,
  Grano M, Kalemaj Z, Mori G, Grassi FR.
  Bone Regeneration Induced by Bone Porcine Block with Bone Marrow Stromal Stem Cells
  in a Minipig Model of Mandibular "Critical Size" Defect.
  Stem Cells International (2017) 2017:9082869. doi:10.1155/2017/9082869

What it does
  1. Checks the SHA-256 of the bundled source files in ../data.
  2. Crops panel (a) (BPB group) and panel (b) (BPB/BMSSCs group) of Figure 5.
  3. Matches SIFT features between the two panels, keeps ratio-test matches, and
     fits a homography with RANSAC. Reports rotation, scale and inlier counts.
  4. Warps panel (a) into the frame of panel (b) and measures NCC, SSIM and MAD
     over the overlapping area.
  5. Writes the evidence figure to ../figures and metrics to ../results/metrics.json.

Usage:  python3 scripts/reproduce.py
Exit status 0 only if every check passes.
"""
import hashlib
import json
import math
import os
import sys

import cv2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
RESULTS = os.path.join(ROOT, "results")

SOURCE_SHA256 = {
    "SCI2017-9082869.005.jpg": "5b1cc94346976e0b10a04659470a99fc4abd3a1ce45589bcb13f6d8d5090ec12",
    "article.xml": "3cb44bfa77db8874fe831698151f37d0efe5733e321bf773afaf555ebdbcac78",
}

# Expected values (from the original run). SIFT/RANSAC is deterministic for a given
# OpenCV build in practice, but small numeric drift across builds is tolerated.
EXPECTED = {
    "inliers": 400,
    "good_matches": 463,
    "angle_deg": 90.39,
    "scale": 0.9687,
    "ncc": 0.9220,
    "ssim": 0.9212,
}

checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}{': ' + detail if detail else ''}")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def global_ssim(a, b, mask):
    x = a[mask].astype(np.float64)
    y = b[mask].astype(np.float64)
    mux, muy = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cov = np.mean((x - mux) * (y - muy))
    c1, c2 = (0.01 * 255) ** 2, (0.03 * 255) ** 2
    return float(((2 * mux * muy + c1) * (2 * cov + c2)) /
                 ((mux ** 2 + muy ** 2 + c1) * (vx + vy + c2) + 1e-12))


def analyze_pair(img1, img2):
    g1 = cv2.cvtColor(img1, cv2.COLOR_BGR2GRAY)
    g2 = cv2.cvtColor(img2, cv2.COLOR_BGR2GRAY)
    sift = cv2.SIFT_create(nfeatures=4000, contrastThreshold=0.012)
    kp1, d1 = sift.detectAndCompute(g1, None)
    kp2, d2 = sift.detectAndCompute(g2, None)
    bf = cv2.BFMatcher()
    good = [m for m, n in bf.knnMatch(d1, d2, k=2) if m.distance < 0.76 * n.distance]
    sp = np.float32([kp1[m.queryIdx].pt for m in good])
    dp = np.float32([kp2[m.trainIdx].pt for m in good])
    M, inl = cv2.findHomography(sp, dp, cv2.RANSAC, 3.5)
    nin = int(inl.sum())
    A = M[:2, :2] / M[2, 2]
    U, S, Vt = np.linalg.svd(A)
    R = U @ Vt
    ang = math.degrees(math.atan2(R[1, 0], R[0, 0]))
    scale = math.sqrt(float(S[0] * S[1]))
    det = float(np.linalg.det(A))
    h2, w2 = g2.shape[:2]
    warped = cv2.warpPerspective(img1, M, (w2, h2))
    wg = cv2.cvtColor(warped, cv2.COLOR_BGR2GRAY)
    ones = cv2.warpPerspective(np.ones_like(g1) * 255, M, (w2, h2))
    valid = (ones > 200) & (wg > 3) & (wg < 248) & (g2 > 3) & (g2 < 248)
    a = wg[valid].astype(np.float64)
    b = g2[valid].astype(np.float64)
    a0, b0 = a - a.mean(), b - b.mean()
    ncc = float(np.dot(a0, b0) / (np.linalg.norm(a0) * np.linalg.norm(b0) + 1e-12))
    metrics = {
        "inliers": nin,
        "good_matches": len(good),
        "angle_deg": round(ang, 2),
        "scale": round(scale, 4),
        "det": round(det, 4),
        "tx": round(float(M[0, 2] / M[2, 2]), 1),
        "ty": round(float(M[1, 2] / M[2, 2]), 1),
        "overlap_px": int(valid.sum()),
        "ncc": round(ncc, 4),
        "ssim": round(global_ssim(wg, g2, valid), 4),
        "mad": round(float(np.mean(np.abs(a - b))), 2),
    }
    return metrics, M, warped, wg, valid


def evidence(p_a, p_b, M, warped, wg, valid, m, path):
    h1, w1 = p_a.shape[:2]
    h2, w2 = p_b.shape[:2]
    a_ann, b_ann = p_a.copy(), p_b.copy()
    c1 = np.float32([[0, 0], [w1, 0], [w1, h1], [0, h1]]).reshape(-1, 1, 2)
    cv2.polylines(b_ann, [np.int32(cv2.perspectiveTransform(c1, M))], True, (0, 220, 0), 2)
    c2 = np.float32([[0, 0], [w2, 0], [w2, h2], [0, h2]]).reshape(-1, 1, 2)
    cv2.polylines(a_ann, [np.int32(cv2.perspectiveTransform(c2, np.linalg.inv(M)))], True, (0, 220, 0), 2)
    overlay = cv2.addWeighted(warped, 0.5, p_b, 0.5, 0)
    g2 = cv2.cvtColor(p_b, cv2.COLOR_BGR2GRAY)
    d = np.clip(np.abs(wg.astype(np.int16) - g2.astype(np.int16)) * 3, 0, 255).astype(np.uint8)
    d[~valid] = 0
    diff = cv2.applyColorMap(d, cv2.COLORMAP_INFERNO)
    th = 420

    def rh(im):
        s = th / im.shape[0]
        return cv2.resize(im, (int(im.shape[1] * s), th), interpolation=cv2.INTER_AREA)

    tiles = [
        (rh(a_ann), "Fig 5(a): BPB group"),
        (rh(b_ann), "Fig 5(b): BPB/BMSSCs group"),
        (rh(overlay), f"Overlay (rot={m['angle_deg']:.1f}, sc={m['scale']:.2f})"),
        (rh(diff), f"Abs diff x3 (NCC={m['ncc']:.3f}, SSIM={m['ssim']:.3f})"),
    ]
    pad, header = 12, 34
    total_w = sum(t[0].shape[1] for t in tiles) + pad * (len(tiles) + 1)
    canvas = np.full((th + header + pad * 2, total_w, 3), 255, np.uint8)
    x = pad
    for tile, title in tiles:
        cv2.putText(canvas, title, (x, 24), cv2.FONT_HERSHEY_SIMPLEX, 0.5, (20, 20, 20), 1, cv2.LINE_AA)
        canvas[header + pad:header + pad + th, x:x + tile.shape[1]] = tile
        x += tile.shape[1] + pad
    cv2.imwrite(path, canvas)


def main():
    for name, want in SOURCE_SHA256.items():
        got = sha256(os.path.join(DATA, name))
        check(f"SHA-256 of data/{name}", got == want, got)

    fig = cv2.imread(os.path.join(DATA, "SCI2017-9082869.005.jpg"))
    check("Figure 5 image loads at 652 x 520", fig is not None and fig.shape[:2] == (520, 652),
          str(None if fig is None else fig.shape))
    h, w = fig.shape[:2]
    p_a = fig[5:int(h * 0.92), 5:int(w * 0.475)]
    p_b = fig[5:int(h * 0.92), int(w * 0.485):w - 5]

    m, M, warped, wg, valid = analyze_pair(p_a, p_b)
    print(json.dumps(m))

    check("At least 350 RANSAC inliers", m["inliers"] >= 350, f"{m['inliers']}/{m['good_matches']}")
    check("Inlier fraction at least 0.80", m["inliers"] / max(m["good_matches"], 1) >= 0.80,
          f"{m['inliers'] / max(m['good_matches'], 1):.3f}")
    check("Rotation is about +90 degrees (within 2)", abs(m["angle_deg"] - 90.39) <= 2.0, f"{m['angle_deg']}")
    check("No reflection (determinant positive)", m["det"] > 0, f"{m['det']}")
    check("Scale near 1 (within 0.05)", abs(m["scale"] - 1) <= 0.05, f"{m['scale']}")
    check("Overlap at least 80,000 px", m["overlap_px"] >= 80000, f"{m['overlap_px']}")
    check("NCC at least 0.90", m["ncc"] >= 0.90, f"{m['ncc']}")
    check("SSIM at least 0.90", m["ssim"] >= 0.90, f"{m['ssim']}")

    os.makedirs(FIGS, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(FIGS, "evidence_fig5a_vs_fig5b.png")
    evidence(p_a, p_b, M, warped, wg, valid, m, out)
    check("Evidence figure written", os.path.exists(out) and os.path.getsize(out) > 10000, out)
    with open(os.path.join(RESULTS, "metrics.json"), "w") as f:
        json.dump(m, f, indent=2)

    passed = sum(ok for _, ok, _ in checks)
    print(f"{passed}/{len(checks)} checks passed")
    sys.exit(0 if passed == len(checks) else 1)


if __name__ == "__main__":
    main()
