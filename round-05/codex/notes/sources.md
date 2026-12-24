# 文献与数据核对 / Sources and provenance

**2026-12-24，珀斯 / Perth.** 定向核对，未做系统性查新。Targeted checks only, no priority claim.

## Data

[LaSapphire4483/circumbinary-orbit-study · fd36966c · round-04](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04) is the sole repository baseline. The five CSV inputs are from its data folder. Their local digests and the two pre-run notes are recorded in ../freeze.txt. The pilot predates this phase. Use of the supplied material here is private. No public redistribution rights are assumed.

- [Common functions](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04/src/common_r4.py) · short-window mean estimator, initializer, classifier.
- [Calibration](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04/src/run_p2_fast_and_audit.py) · measure_w4b_mean_matched, _nonlin_worker. The external companion is off by default for this calibration.
- [Empirical model](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04/src/run_p4_mechanisms_and_ind.py) · integrate_empirical_w4b_ode and run_independent_points, including phase generator.
- [Original report](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04/report.zh.md) §2.4 and Fig. 3. 第四轮已提出转折点可能随间距移动。本次对限定模型给出解析上界，补充相同瞬时状态的频率对照及 11∶2 角诊断。Round 04 already suggested a moving turnover. The present checks add a bound, state-preserving extractions and an exploratory inner harmonic diagnostic.

## Selected literature

OpenAlex searches used “circumbinary planet apsidal precession free eccentricity” and “环双星行星 拱线进动 自由偏心率” (first three hits per query). The latter did not establish a relevant Chinese-language paper. The ADS record 2016MNRAS.459.2925X returned a generic landing page in this environment. I read selected passages of the open arXiv versions, checked identifiers against arXiv records and queried Crossref. The Mardling Crossref request was rate-limited, so I used the OpenAlex DOI record. Metadata are in references.json and mardling.json. These are journal articles. The equation references are to the linked preprints, all v1. No exhaustive erratum search or full journal/preprint comparison was performed.

1. G. C. K. Leung & M. H. Lee, *An Analytic Theory for the Orbits of Circumbinary Planets*, ApJ 763, 107. [DOI](https://doi.org/10.1088/0004-637X/763/2/107) · [arXiv](https://arxiv.org/abs/1212.2545v1). Text following Eq. 36, pp. 8–9, separates guiding-center, epicyclic and forced motion and describes apsidal precession. 支持区分瞬时偏心率和自由分量，未验证本文的高偏心率代理量。
2. B. C. Bromley & S. J. Kenyon, *On the Estimation of Circumbinary Orbital Properties*, AJ 161, 25. [DOI](https://doi.org/10.3847/1538-3881/abcbfb) · [arXiv](https://arxiv.org/abs/2011.13376v1). Discussion after Eq. 8 on loss of accuracy with free eccentricity in linearized theory. 线性估计会有随偏心率增大的误差，不能据此确认此处的物理机制。
3. W. Xu & D. Lai (2016), *Disruption of planetary orbits through evection resonance with an external companion*, MNRAS 459, 2925–2939. [DOI](https://doi.org/10.1093/mnras/stw890) · [arXiv](https://arxiv.org/abs/1602.04751v1). Eqs. 11 and 26 give theoretical context for apsidal precession and the reduced evection Hamiltonian. The bound in the report was derived for the specific repository implementation.
4. R. A. Mardling (2013), *New developments for modern celestial mechanics – I. General coplanar three-body systems. Application to exoplanets*, MNRAS 435, 2187–2226. [DOI](https://doi.org/10.1093/mnras/stt1438) · [arXiv](https://arxiv.org/abs/1308.0607v1). Eq. 23 with m = n = 2 and n′ = 11 yields the negative of the inner angle used here. The sign leaves angular span invariant. See also footnote 8 on the limits of a libration diagnosis. 该角涉及内双星与环双星行星。理论允许此谐波，有限时段的角摆动不能单独确证共振机制。

**引文勘误 / Citation correction.** The [Round 04 English literature table](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04/literature.en.md) lists stw863 and 1602.02096 for Xu & Lai (2016). The correct pair is stw890 and 1602.04751. The [mislinked preprint](https://arxiv.org/abs/1602.02096) concerns thermal Ising transitions. 仅在本地记录，未改仓库。
