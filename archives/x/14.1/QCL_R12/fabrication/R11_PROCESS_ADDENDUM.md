# R11 process review addendum — HOLD
12 December 2026 KST. No fabrication order or production approval.

- R10 active-layer tables, cap, carrier, receiver, and material assumptions remain the input. Retain R10 mask for comparison, not fabrication without approval.
- Review only: `QCL_R11_review.gds` / `r11_mask_rectangles.csv`. Top metal inset 1 um on all four sides of the rectangle. Mid-IR aperture side inset 2 um, axial inset 5 um; fanout starts 2.5 um inward, on qualified dielectric. THz stripe remains a separate carrier surface.
- Relative alignment allocation +/-0.5 um and edge-position allocations +/-0.1 um for each adjacent edge give a 0.3 um minimum planar clearance. These are allocations, not measured capability. Actual foundry DRC, contact coverage, insulation, transfer and facet optical verification remain HOLD.
- Lower area and model current guard are tabulated in `r11_design.json`. The crowding factor 1.25 is not qualified. New metal coverage changes the optical and thermal problem. Do not reuse R10 optical thresholds as validated R11 data.
- The weighted thermal screen assumes heat only in the active layer. Additional contacts/metal heat must be independently bounded. No pulse schedule is an operating authorization. Require a qualified laser facility, enclosure, interlocks, and thermal/electrical qualification.
- Independent representative lot sampling is required if within-lot correlation is unknown. 477 independent successes per candidate is a mathematical simultaneous zero-failure gate, not measured reliability.
