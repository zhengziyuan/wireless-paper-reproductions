# Figure 10 · final-default grid and graphic readings

[Case 13](../hotspot-fig10-case13-20261229/README.md) is the first fully checked point under the journal's reported global defaults. The setting uses +3 dB NHU QoS and a 0 dB terrestrial Rician factor. It retains full-J interference, reconstructed geometry and the corrected vector QT. The [earlier chapter 3 curves](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/hotspot-native18-replay-20261017) have different parameters and different reference artwork.

## Eligibility of previous outputs

The [pre-expansion audit](eligibility.json) records 18 old native channel contexts. Each has a terrestrial mean-square to variance ratio of 100, whereas the journal default gives 1. All 675 NHU SINRs across the 54 [old selected Python designs](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/hotspot-statistical-validated18-python-v1/independent-complete-scope-receipt.json) fall below the new +3 dB requirement under the full-stream interference convention. None qualifies for reuse as a new solution. The receipt records status at the time of the eligibility decision.

The intended grid has U = 1…6, K = 16 − U, 16 feeds and streams, 25 RIS subpanels, satellite factors 0, 10, 20 dB, and three schemes. It requires 243 starts per language and 1,000 paired draws per selected design. These are coverage targets. See the numerical evidence for actual execution.

## Figure reading

The [54 graphical ordinates](ieee-fig10-readings.json) refer to printed page 3662, Figure 10 in [10.1109/TWC.2023.3309957](https://doi.org/10.1109/TWC.2023.3309957). They are approximate. Colour distinguishes AO, TwoStage and NoRIS. Dashed, dash-dot and solid paths correspond to the linear satellite factors 1, 10 and 100. The HU ticks span 1 to 6. The vertical axis spans 2 to 14 bit/s/Hz.

[The reader](digitize.py) uses a local RGB render at 120 dpi. It begins with manually located marker heights. It isolates coloured line segments by channel differences, omits the marker and legend regions, then estimates each segment with robust weighted linear regression. Adjacent ends and three choices of line mask give a median ordinate at each tick. The mask sensitivity plus one pixel is a reading allowance, with an extra pixel for coinciding first markers. The three U = 1, 20 dB ordinates use the earlier PDF vector reading with a ±0.05 display allowance. The corresponding raster estimates differ from the vector values by less than 0.0022 bit/s/Hz.

Neither this allowance nor an EPS plotting step is a confidence interval. Graphic digitization is performed separately from optimization. No fitted gain, ordinate-based selection or exchange of curve labels is used. No paper page, graphic, author script or large channel cache is distributed. To repeat the raster reading with your own matching render, install NumPy and Pillow and run `python digitize.py PAGE_3662.png`.
