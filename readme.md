# Organoid Growth Quantification

POC made for K.

## What problem this solves

We have brightfield microscopy images of organoids (mini cell clusters) at
different timepoints (day 5, day 9) and in different media. We want a number
that tracks growth, so we can compare conditions.

The official software K was using gives inconsistencies and K suspects this
is due to organoid overlap. This tool avoids that failure by measuring something
that does not require separating touching organoids (up to correction factors).

## What metric?

The metric is area fraction, or the fraction of the imaged field covered by
organoid tissue. This has the following benefits:

- Overlap corrupts COUNT and PER-OBJECT SIZE. It does NOT meaningfully corrupt
  total covered area, because two touching organoids still paint almost the same
  pixels whether or not we can separate them. The only loss is the thin sliver
  where one optically occludes the other, which is small.
- Growth means more tissue, which means higher area fraction. We can only ever
  undercount slightly.

## Why detection uses texture, not brightness

Organoids are not consistently darker or lighter than the background. Some are
darker, some are brighter, some are translucent. A brightness threshold flips
depending on the organoid, and cystic (hollow) centers read as background.

Instead, detection keys on texture, specifically local standard deviation:

- Background (the medium) is smooth. Neighboring pixels are nearly identical.
- Organoid tissue is busy. The leather-like texture, the rim, and internal
  speckle make neighboring pixels differ.

So the question per pixel is "is this neighborhood busy or smooth," not "is this
pixel dark or light." This is naturally immune to the vignette (a dark smooth
corner and a bright smooth center are both smooth, both background) and immune
to the dark-vs-light inconsistency between organoids.

## The processing pipeline

1. Field-of-view mask. Detect the bright circular microscope field and exclude
   any true-black surround. On these images there is no hard field stop, just a
   soft vignette, so this step auto-no-ops and uses the whole frame. It is kept
   in case other wells were shot with a tighter field stop.

2. Vignette flatten. Divide the image by a heavily blurred copy of itself. This
   removes most of the corner darkening so the texture threshold is fair across
   the frame.

3. Texture foreground. Compute local standard deviation in a small window, then
   threshold with Otsu. This gives the raw organoid-vs-background mask.

4. Clean up. Remove tiny specks, close small gaps, and fill enclosed holes so
   cystic (hollow) organoid centers count as inside.

5. Outer edge shrink. Erode the whole foreground inward by a fixed number of
   pixels (default 5) one time. This corrects a known bleed: the texture window
   makes the mask sit a few pixels past the true membrane. Five pixels was
   chosen by overlaying candidate shrink values on the image and picking the one
   that landed on the visible membrane.

6. Watershed split, then merge back. Over-segment aggressively so touching
   organoids get split, then dissolve the cuts that run through thick tissue.
   The logic: a cut at a thin neck is a real adjacency (keep it), a cut through
   thick tissue is slicing a true overlap (dissolve it, treat as one region).
   This prevents the artificial gaps that would otherwise carve away real
   overlap tissue and undercount area.

7. Tapered seam opening. Draw a thin gap along the lines where two organoids
   meet so the overlay shows them as distinct, without touching the outer edge.
   A pixel counts as a seam only if a neighbor is a DIFFERENT organoid label,
   never if the neighbor is background. The gap width tapers with tissue
   thickness: wide at thin necks, narrowing to nothing in thick overlap regions.
   This is computed in one vectorized distance-field pass, not a pixel loop.

8. Measure. Area fraction = covered pixels / field pixels.

## How much each step actually matters

This was measured on the same two images to detect how much the area ratio changed.

- Texture detection (steps 2-4): Important. This is the whole foundation. Without
  it nothing works.
- Outer edge shrink (step 5): Important for the absolute number. Different shrink
  values shift area fraction noticeably. It largely cancels when comparing two
  days, but it must be consistent and is magnification-dependent.
- Texture window size: Important, and is the one knob that can go wrong in a way
  you can see. Too small misses faint interiors, too large (around 19+ on these
  images) bridges gaps between separate organoids and invents tissue. Validate
  by eye.
- Watershed split and merge (step 6), seam opening (step 7): Cosmetic for the
  number. These were refined over many iterations and changed the final area
  fraction by less than one percent. They exist to make the overlay look correct
  so a human can trust the segmentation, not because they change the
  measurement. The overlap-merge does prevent a small undercount, but it is
  minor at the whole-image level.

The growth signal stayed at roughly +77 to +78 percent (day 5 to day 9) across
every non-broken variant we tried. That stability is the real result. The
absolute number moves with parameters, the day-to-day ratio does not.

## Tunable knobs

All are command-line arguments. Defaults in parentheses.

- window (11): texture window in pixels. Safe range 11 to 15 on these images.
  19 and above bridges gaps. The main knob to validate by eye, and the one most
  likely to need adjusting at a different magnification.
- shrink (5): inward edge shrink in pixels. Corrects texture bleed. Pixel-based,
  so it depends on magnification. Use --calibrate to repick it on new images.
- min-area (80): ignore detected blobs smaller than this in square pixels.
  Filters debris.
- oversplit-md (8): watershed seed minimum distance. Smaller splits more
  aggressively.
- thick-thresh (7): cuts running through tissue thicker than this (in pixels)
  are treated as overlaps and dissolved. Higher merges less.
- thickness-cap (10): controls the seam-opening taper. Larger is a gentler
  taper.
- overlap-correct: optional flag. Also reports a Poisson overlap-corrected
  coverage (see below).

## The overlap correction (optional)

With --overlap-correct the tool also reports $-\ln(1 - v)$, where $v$ is the measured
area fraction.

The reasoning is that if organoids were placed independently and uniformly at
random (this is a Poisson distribution to be exact), the visible covered fraction
$v$ relates to the would-be coverage if nothing overlapped by $v = 1 - \exp(-\text{coverage})$.
Inverting gives $\text{coverage} = -\ln(1 - v)$.

Important caveats:

- This ASSUMES random uniform placement. Real organoids clump, which makes
  overlap worse than this model predicts. So the corrected value is best read as
  a lower bound on true coverage, not a precise figure.
- The bias it corrects grows with density, so it does NOT cancel between day 5
  and day 9 (day 9 is denser). The raw area fraction is conservative (it
  understates growth as crowding increases). Report raw as primary, corrected as
  a sensitivity check.

## Known inefficiencies and limitations

- Everything is in pixels squared. To get real units (square microns) the images
  must be calibrated against a scale bar. Comparing days only makes sense if both
  were shot at the same magnification.
- The 5 pixel shrink and the various pixel thresholds are tied to the
  magnification of these specific images. They must be rechecked if the
  magnification changes.
- Per-organoid sizing is intentionally not provided. The dense overlap clusters
  cannot be reliably separated from a single 2D brightfield image. Any
  per-object number from the crowded regions would be approximate at best.
- The watershed under-splits dense clusters and the merge step can over-fuse in
  some configurations. This is why these steps are treated as cosmetic and the
  trustworthy output is area fraction.
- Edge-clipped organoids: their visible pixels count toward area fraction but they
  are not filled. The reasoning is that their true full size is unknowable
  since they continue past the frame.
- This is a proof of concept on two images. A real conclusion about which medium
  grows more needs the tool run across all replicate wells, not a single pair.

## A note on validation

The number was stable across many algorithm variants, which is reassuring, but
two images is a sample of one per condition. Trust the method only after running
it on the full set of wells and confirming the trend holds. The QC overlay images
exist so each result can be eyeballed rather than taken on faith.

## Manual fill review (not implemented, noted for later)

One step that was considered and left out: manual review of hole-filling.

Step 4 fills enclosed holes so cystic (hollow) organoid centers count as inside.
This is usually correct, but a fill is a guess: a large enclosed gap could be a
real cystic interior (should fill) or a genuine empty space, for example a ring
of separate organoids surrounding background (should not fill). On these two
images there were no questionable large fills, so nothing was wired in.

If this becomes a problem on other wells, two levels of fix:

- Lightweight, batch-compatible, no GUI. Add a flag that detects fills above a
  size threshold, skips auto-filling them, saves a review overlay with those
  candidate regions outlined in red, and logs them to the CSV. The user reviews
  the flagged images after a run and re-runs the few that need a different
  decision. This catches most of the value without an interactive interface.

- Full interactive review. A click-to-accept or reject interface per fill. This
  needs a real interactive image tool, not a batch script. The right tool for
  this is napari, which is built for exactly this kind of mask editing and
  review. That would be a separate small application rather than an argument to
  this script.

Neither is built into the current tool. It is flagged here so the option is on
record if the data later calls for it.
