# ReliaLab

**Test-retest and inter-rater reliability for rehabilitation research, in the browser.** Paste a subjects × sessions (or raters) table and ReliaLab reports all six intraclass correlation coefficients with 95% confidence intervals, the standard error of measurement (SEM), the minimal detectable change (MDC95) and a Bland–Altman agreement plot. A built-in simulator shows students how between-subject spread, measurement error and systematic bias change an ICC.

**Live:** https://chiru-6.github.io/relialab/

## Features

- **All six ICC forms** (Shrout & Fleiss 1979 notation; McGraw & Wong 1996 models): ICC(1,1), ICC(2,1), ICC(3,1) and their average-measure versions, each with a 95% CI, F test and p value
- **Interpretation** using Koo & Li (2016) bands, judged across the whole confidence interval
- **SEM** = SD × √(1 − ICC) and **MDC95** = 1.96 × √2 × SEM in the measure's own units (√MSE also shown)
- **Bland–Altman plot** for any two sessions: bias with its 95% CI and limits of agreement
- **Results sentence** ready to copy into a paper or assignment
- **Teaching simulator:** sliders for true-score spread, measurement error and a systematic session shift, with ICC(2,1) and ICC(3,1) updating live
- Works offline once loaded; data never leaves the browser

## Verified

- Reproduces the published Shrout & Fleiss (1979) example: 0.17, 0.29, 0.71, 0.44, 0.62, 0.91
- ICCs and confidence intervals match the [Pingouin](https://pingouin-stats.org/) Python library to within its 2-decimal rounding on the published example and four random datasets (2–4 raters, 5–30 subjects)
- Bland–Altman statistics checked against NumPy/SciPy

## Files

- `index.html`: the interface
- `stats.js`: the statistics core (incomplete beta, F quantiles, two-way ANOVA, ICCs and CIs, SEM/MDC, Bland–Altman); also runs in Node with `require('./stats.js')`

## References

Shrout & Fleiss (1979) *Psychol Bull*; McGraw & Wong (1996) *Psychol Methods*; Koo & Li (2016) *J Chiropr Med*; Weir (2005) *J Strength Cond Res*.

A teaching and portfolio project, not a substitute for statistical consultation.

---

Built by **Chirandan Raaman Murugan**, MS Computer Science, Texas Tech University · [Portfolio](https://portfolio-delta-black-88.vercel.app/) · [GitHub](https://github.com/chiru-6)
