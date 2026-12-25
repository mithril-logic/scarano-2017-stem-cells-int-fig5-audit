# Same histology section, rotated 90 degrees and relabelled, shown for two treatment groups in Figure 5 of Scarano et al., *Stem Cells International* (2017)

**Audit by lordmaster (mithril-logic)**

## Summary

In Figure 5 of Scarano et al., *Stem Cells International* (2017), the lower part of panel **(b)**, labelled **"BPB/BMSSCs group"** (porcine bone block plus bone marrow stromal stem cells), is the same histology section as panel **(a)**, labelled **"BPB group"** (porcine bone block alone), rotated by about 90 degrees.

The two panels are presented as two different treatment groups. The section in (b) carries its own orientation text, "BPB" labels and arrows, placed differently from those in (a). Rotating one section by 90 degrees, cropping a shifted part of it, and adding new labels cannot happen by an accidental copy and paste, and one section cannot be the result of both treatments. This is incompatible with an honest assembly error.

## Paper

> Scarano A, Crincoli V, Di Benedetto A, Cozzolino V, Lorusso F, Podaliri Vulpiani M, Grano M, Kalemaj Z, Mori G, Grassi FR.
> Bone Regeneration Induced by Bone Porcine Block with Bone Marrow Stromal Stem Cells in a Minipig Model of Mandibular "Critical Size" Defect.
> *Stem Cells International* (2017) 2017:9082869. Published online 2 May 2017.
> DOI: [10.1155/2017/9082869](https://doi.org/10.1155/2017/9082869) · PMID 28553359 · PMCID: PMC5434233

Figure 5 caption, from the PMC article XML:

> "Figure 5 (a) BPB group. New bone surrounded the block material (BPB). New bone (arrows) extended also in the central part of the bone defects. Acid fuchsin and toluidine. Bar = 200 μ. (b) BPB/BMSSCs group. New bone (arrows) was deposited in the block material (BPB). No fibrous tissue was observed in the defect area. Acid fuchsin and toluidine. Bar = 200 μ."

## Evidence

![Figure 5 panel (a) compared with panel (b)](figures/evidence_fig5a_vs_fig5b.png)

*Left to right: panel (a), panel (b), panel (a) rotated and scaled into the frame of panel (b) and overlaid at 50%, and the absolute difference (3x enhanced) inside the overlap. Green outlines mark the overlapping region.*

What the comparison shows:

* The trabecular pattern in the lower part of panel (b) lines up with panel (a) after a rotation of **+90.39 degrees** and a scale of **0.9687**, with no reflection.
* SIFT feature matching with RANSAC finds **400 of 463** ratio-test matches consistent with that single rotation, scale and shift.
* Inside the overlap (92,287 pixels), the normalised cross-correlation is **0.922** and SSIM is **0.921**. The mean absolute difference is 10.94 of 255.
* In the difference image, the tissue itself is nearly black (it matches), and the bright marks are the arrows, the "BPB" labels and the orientation text, which were drawn separately on each panel.
* The orientation label "Internal portion of bone defect" sits along the bottom of panel (a). In panel (b) the same edge of the section is on the left, and a new "Internal portion of bone defect" label is drawn along the bottom.

All numbers are recomputed by [`scripts/reproduce.py`](scripts/reproduce.py) from the unmodified figure file in [`data/`](data/).

## Why this rules out an honest error

Panels (a) and (b) compare the scaffold alone with the scaffold plus stem cells. A single section cannot show both. The 90 degree rotation, the shifted crop, and the separately placed labels and arrows show the section was reused as an image and presented again under a different group label. A plain copy and paste of the same file would not produce a 90 degree rotation with new labels.

## Related observation, not a duplication

Figure 4(b) of the same paper is a 2.38x zoomed crop of Figure 4(a), and the caption discloses this ("Previous image at higher magnification"). Both panels print "Bar = 200 μ" despite the magnification difference, which is a minor annotation inconsistency, not image reuse.

## Novelty

As of 24 December 2026, Crossref lists no correction, expression of concern or retraction for this DOI. The research run that found this reported no matching PubPeer or Retraction Watch entries from web searches. PubPeer blocks automated checks (HTTP 403), so novelty on PubPeer is unconfirmed.

This paper came up while screening open-access papers by the Grano, Colaianni, Storlino and Mori group, after a 24 December 2026 post on X flagged a different paper from that group (Storlino et al., *Cells* 2025, 10.3390/cells14221816). That flagged paper is already public and is not part of this repository.

## Data files

See [`data/MANIFEST.md`](data/MANIFEST.md) for descriptions, sizes, SHA-256 checksums and official URLs.

## Reproducing

```bash
git clone https://github.com/mithril-logic/scarano-2017-stem-cells-int-fig5-audit
cd scarano-2017-stem-cells-int-fig5-audit
pip install -r scripts/requirements.txt
python3 scripts/reproduce.py
```

The script exits with status 0 only if all 12 checks pass, and prints `12/12 checks passed`.

## Repository layout

```
README.md                 this write-up
figures/                  evidence figure
scripts/reproduce.py      verification script
scripts/requirements.txt  Python dependencies
results/metrics.json      metrics written by the script
data/                     unmodified source files
data/MANIFEST.md          file list, descriptions, sizes, SHA-256, official URLs
data/SHA256SUMS           SHA-256 checksums of the bundled files
```

## Licence note

The article is open access under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The bundled figure and article XML are unmodified copies from PMC, included for criticism and review. The image in `figures/` is computed from the figure file.
