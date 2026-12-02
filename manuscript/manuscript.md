# Most antibody–drug conjugate targets in urothelial carcinoma vary with TP53/RB1 progression; NECTIN-4, TROP-2 and SEZ6 switch at the neuroendocrine phenotype

@Trung Ngo · Taipei Medical University; Department of Urology and Renal Transplantation, People's Hospital 115, Ho Chi Minh City · Dec 2, 2026

**Background.** Antibody-drug conjugates have made the surface antigen a treatment decision in urothelial carcinoma, and the field assumes that target expression erodes progressively as tumours advance along a TP53/RB1-driven trajectory toward neuroendocrine transformation. Whether that erosion is a gradient, which could be anticipated, or a switch, which could not, has not been tested.

**Methods.** A 50-gene transcriptional axis of TP53/RB1 co-alteration was derived in the 398 TCGA-BLCA tumours not classified as neuroendocrine-like, selected on the genotype contrast alone, validated by nested cross-validation and in IMvigor210, and tested against 46 ADC targets. Each target was also tested against a phenotype axis built from classifier centroids rebuilt without any target gene, and against the neuroendocrine-like class. Analyses were repeated with TP53/RB1 alteration itself as the exposure, extended to UROMOL (371 non-muscle-invasive tumours), and to a transformation time course in which TP53 and RB1 are suppressed from the first timepoint.

**Results.** The axis reached an out-of-sample AUC of 0.802 and replicated externally at +0.99 SD per co-alteration (95% CI 0.64 to 1.33). Along it, 21 of 46 targets varied with concordant sign and FDR below 0.05 in both cohorts, among them HER2, cMET, MSLN and SLITRK6. NECTIN-4, TROP-2 and SEZ6 did not vary along either axis, and the DNA alteration itself predicted neither target expression (effects above 0.27 SD excluded for NECTIN-4) nor luminal differentiation (-0.08, 95% CI -0.30 to +0.15), which rules out mediation through that path. What governed these three was differentiation state: luminal programme score predicted NECTIN-4 at +0.75, +0.72 and +0.50 per SD across three cohorts. Against conventional tumours matched to the same axis score, neuroendocrine-like tumours differed by -1.49 and -1.32 SD for NECTIN-4, -1.55 and -1.86 for TROP-2 and +5.03 and +3.74 for SEZ6, while the 30 highest-scoring conventional tumours, lying further along the axis than the neuroendocrine-like cases, carried ordinary expression. Targets separated into three modes of variation: 21 graded along the genotype axis, 5 graded along the phenotype axis and also stepping, DLL3 foremost, and 9 that only step, including both approved urothelial targets.

**Conclusions.** ADC target variation in urothelial carcinoma has three modes, and the targets of approved agents occupy the one that progression cannot predict. For NECTIN-4, TROP-2 and SEZ6, expression is set by differentiation state and switches at the neuroendocrine-like phenotype, so target assessment must be contemporaneous with treatment rather than inferred from stage or genotype.

## Introduction

A patient with advanced urothelial carcinoma progresses on enfortumab vedotin. The next decision is whether the NECTIN-4 that the drug needs is still there, and whether sacituzumab govitecan's target has gone the same way. Rebiopsy is invasive and often impractical, so in practice the question is answered by inference: the disease has advanced, so the urothelial programme has presumably eroded, so the target has presumably gone with it. This paper tests whether that inference is sound.

The reasoning behind it is sound in its parts. TP53 and RB1 alteration accumulates with progression and co-alteration is the genotype most consistently associated with neuroendocrine transformation. Neuroendocrine tumours express low NECTIN-4 and high DLL3 and SEZ6, a different repertoire entirely. Put together, the parts suggest a trajectory along which urothelial targets fall and neuroendocrine targets rise, with transformation at its end. If that trajectory exists, target status can be estimated from how far along it a tumour sits.

What has been shown does not reach that far. Immunohistochemical work in small-cell bladder carcinoma reports low or absent membranous Nectin-4 alongside DLL3 overexpression, and transcriptional surveys report TROP2 depletion confined to the neuroendocrine subtype. These compare established neuroendocrine tumours with conventional ones. They establish that two states differ. They do not establish that conventional tumours approach the neuroendocrine state gradually, nor that TP53/RB1 status is what carries them there. A difference between two groups and a gradient within one license different clinical decisions, and only the gradient licenses inference from stage.

The distinction can be tested directly, provided the instrument used to test it is known to work. We derive a transcriptional axis of TP53/RB1 co-alteration in conventional tumours and establish its sensitivity by showing how many ADC targets it does move, before asking whether the clinically relevant ones are among them. We then replace the axis with the genotype itself, separate the contributions of differentiation state and of the neuroendocrine phenotype, and test the resulting picture in an experimental system where the genotype is fixed from the outset and only the phenotype varies.

The answer is that target variation has three modes rather than one, and that the targets of the two approved agents occupy the mode progression cannot predict.

## Results

## Most ADC targets vary along a TP53/RB1 progression axis

Twenty-one of 46 antibody-drug conjugate targets varied along a validated axis of TP53/RB1 co-alteration, with concordant sign and FDR below 0.05 in both cohorts (Figure 1a): 5T4, AXL, CD46, CDH6, CLDN6, ENPP3, FGFR3, FOLR1, GPC3, HER2, HER3, LY6E, MSLN, MUC1, MUC16, SLITRK6, STEAP1, TF, TIM-1, TMEFF2 and cMET. Effect sizes ran from 0.10 to 0.52 SD per SD of axis score.

The axis was derived in the 398 TCGA-BLCA tumours not classified as neuroendocrine-like, of which 67 carried both TP53 and RB1 alteration. Genes were ranked on the genotype contrast alone, adjusted for proliferation, basal and luminal differentiation entered separately, and stromal signalling, and filtered on significance, effect size and expression; the 13 ADC target genes, 5 genotype genes and 19 literature-defined neuroendocrine markers were excluded. No quantity derived from the neuroendocrine-like tumours entered selection or ranking.

| Property | TCGA-BLCA | IMvigor210 |
| --- | --- | --- |
| Tumours analysed (co-altered) | 398 (67) | 341 (25) |
| Beta per co-alteration | +1.36 (+1.17, +1.55) | +0.99 (+0.64, +1.33) |
| AUC after removing proliferation | 0.868 (in-sample) | 0.753 (external) |
| Out-of-sample AUC, nested CV | 0.802 (SD 0.054) | — |
| Correlation with luminal programme | -0.44 | -0.24 |
| Neuroendocrine-like percentile | 0.80 | 0.84 |

Performance did not depend on gene-set size: nested cross-validation, with selection repeated inside each training fold, gave AUCs of 0.795, 0.802, 0.796 and 0.785 for 10, 25, 50 and 100 genes per direction. Individual genes were unstable across bootstrap resamples (median selection frequency 0.34) while the score was not: scores built from independently reselected gene lists correlated with the final score at a median r of 0.925 (range 0.770 to 0.970).

The axis is not a neuroendocrine axis. Neuroendocrine-like tumours, excluded from derivation and therefore out of sample, fell at the 80th and 84th percentile rather than at the extreme, and the 30 highest-scoring conventional tumours reached +2.13 and +2.10 against a neuroendocrine-like mean of +0.88 and +0.99. Thirty-five of the 50 genes happened to move in the same direction in neuroendocrine-like tumours (binomial p = 0.01), a property of the data rather than a selection criterion.

## NECTIN-4, TROP-2 and SEZ6 are the exceptions

The three targets with approved or late-stage conjugates in urothelial and neuroendocrine disease showed no reproducible gradient along the axis, nor along a second, independently constructed one (Figure 1a, b).

The phenotype axis is each tumour's correlation with the neuroendocrine-like centroid of the consensus classifier, computed after removing every ADC target gene present in that centroid. Both models carried the same covariates: proliferation, basal and luminal differentiation separately, stromal signalling and an epithelial-content proxy.

| Target | Genotype axis, TCGA | Genotype axis, IMvigor210 | Phenotype axis, TCGA | Phenotype axis, IMvigor210 |
| --- | --- | --- | --- | --- |
| NECTIN-4 | -0.04 (-0.12, +0.04) | -0.09 (-0.17, -0.01) | -0.11 (-0.22, -0.01) | +0.02 (-0.10, +0.14) |
| TROP-2 | +0.13 (+0.06, +0.21) | +0.09 (+0.00, +0.17) | -0.25 (-0.35, -0.15) | -0.12 (-0.25, +0.01) |
| SEZ6 | +0.08 (-0.00, +0.16) | -0.03 (-0.12, +0.05) | +0.25 (+0.14, +0.35) | +0.05 (-0.08, +0.18) |
| DLL3 | -0.12 (-0.23, -0.01) | -0.07 (-0.18, +0.05) | +0.57 (+0.43, +0.70) | +0.54 (+0.38, +0.70) |

No estimate for NECTIN-4, TROP-2 or SEZ6 replicated in sign and significance across both cohorts on either axis, and TROP-2 moved in opposite directions on the two axes within TCGA. DLL3 was the single exception, rising along the phenotype axis by +0.57 and +0.54 SD per SD with intervals far from zero, while showing no reproducible relationship with the genotype axis.

## The TP53/RB1 genotype predicts neither target expression nor luminal differentiation

With the DNA alteration itself as the exposure, in place of any expression proxy, no ADC target was associated with TP53/RB1 co-alteration in either cohort (Figure 2a).

Among conventional tumours, adjusted for the same covariates, co-alteration was associated with -0.03 SD of NECTIN-4 in TCGA (95% CI -0.27 to +0.22) and -0.12 in IMvigor210 (-0.50 to +0.27). TROP-2, DLL3 and SEZ6 were likewise null in both cohorts, and no estimate replicated in sign. With 67 co-altered tumours against 331, TCGA could detect 0.38 SD at 80% power, and the interval for NECTIN-4 excludes any effect larger than 0.27 SD.

Co-alteration also failed to predict the programme through which it was supposed to act. The association with luminal programme score (Figure 2b) was -0.08 in TCGA (-0.30 to +0.15, p = 0.5) and +0.16 in IMvigor210 (-0.22 to +0.53, p = 0.4). Luminal differentiation therefore cannot mediate a genotype effect on anything downstream, and conditioning on it in the preceding sections is adjustment for a confounder rather than for a mediator.

One cohort dissents. In UROMOL, where 12 of 371 non-muscle-invasive tumours carried co-alteration by mutation calling alone, co-alteration was associated with -0.65 SD of NECTIN-4 (-1.16 to -0.14, p = 0.01) after the same adjustment, an estimate robust to leave-one-out deletion of each case (beta -0.49 to -0.78, p below 0.05 in 11 of 12) and to 10,000 permutations (p = 0.023). Co-alteration was also associated with lower luminal score in that cohort (-0.58, -1.16 to +0.01).

## Luminal differentiation governs the exceptions

Across three cohorts spanning non-muscle-invasive, muscle-invasive and metastatic disease, the luminal programme predicted NECTIN-4 and TROP-2 an order of magnitude more strongly than anything attributable to progression.

| Cohort | Stage | n | NECTIN-4 per SD luminal | TROP-2 per SD luminal |
| --- | --- | --- | --- | --- |
| TCGA-BLCA | Muscle-invasive | 398 | +0.75 (+0.67, +0.83) | +0.61 (+0.53, +0.69) |
| IMvigor210 | Metastatic | 341 | +0.72 (+0.64, +0.79) | +0.55 (+0.46, +0.64) |
| UROMOL | Non-muscle-invasive | 371 | +0.50 (+0.42, +0.59) | +0.53 (+0.44, +0.62) |

All three estimates come from one model, adjusted for proliferation, basal differentiation and stromal signalling, and every interval excludes zero by a wide margin (Figure 2c). The two axes differ in how much of this programme they carry. The 50-gene axis correlates with the luminal programme at -0.44 in TCGA; TP53/RB1 co-alteration correlates with it at -0.12.

## A discontinuity at the neuroendocrine-like phenotype

Neuroendocrine-like tumours differed from conventional tumours matched to the same axis score by 1.3 to 5.0 SD in all four targets, in both cohorts, with every interval excluding zero (Figure 3).

Each neuroendocrine-like tumour was matched to the five conventional tumours closest in axis score, giving matched sets whose mean scores differed by 0.01 SD or less. The contrast was estimated with adjustment for proliferation, basal and luminal differentiation, stromal signalling and epithelial content.

| Target | TCGA | IMvigor210 |
| --- | --- | --- |
| NECTIN-4 | -1.49 (-2.05, -0.93) | -1.32 (-1.88, -0.75) |
| TROP-2 | -1.55 (-2.10, -1.00) | -1.86 (-2.48, -1.24) |
| DLL3 | +1.25 (+0.43, +2.06) | +1.64 (+0.86, +2.43) |
| SEZ6 | +5.03 (+4.35, +5.71) | +3.74 (+3.03, +4.46) |

Neuroendocrine-like tumours sat at +0.88 and +0.99 on the axis, while the 30 highest-scoring conventional tumours reached +2.13 and +2.10. Those tumours, further along the axis than the neuroendocrine-like cases themselves, carried ordinary target expression.

**Classification independent of the measured endpoints.** The consensus classifier's centroids contain 13 of the 46 panel genes, among them NECTIN4, TACSTD2, SEZ6, NCAM1 and ERBB2, with weights in the direction reported above: NECTIN4 is -0.44 in the neuroendocrine-like centroid against +1.02 to +1.41 in the luminal centroids, and SEZ6 is +0.87 against -0.49 to -0.53. Centroids were rebuilt from the remaining 844 genes and both cohorts reclassified. The neuroendocrine-like label was unchanged: the same six tumours in each cohort, with 2 of 408 and 3 of 347 samples changing class elsewhere. Every contrast and phenotype axis in this paper uses the endpoint-free centroids.

## Three modes of ADC target variation

Applying the same three tests to all 46 targets present in both cohorts separates them into three modes of variation (Figure 1).

| Mode | n | Targets |
| --- | --- | --- |
| Graded along the genotype axis | 21 | 5T4, AXL, CD46, CDH6, CLDN6, ENPP3, FGFR3, FOLR1, GPC3, HER2, HER3, LY6E, MSLN, MUC1, MUC16, SLITRK6, STEAP1, TF, TIM-1, TMEFF2, cMET |
| Graded along the phenotype axis, and stepping | 5 | CDON, DLL3, GPC2, ITGB6, PTK7 |
| Stepping only, with no gradient on either axis | 9 | CD56, DCLK1, EGFR, EPCAM, GRPR, NECTIN-4, ROR1, SEZ6, TROP-2 |

Mode membership required replication: FDR below 0.05 in both cohorts with concordant sign, for the genotype axis, the phenotype axis and the adjusted neuroendocrine-like contrast respectively. Nineteen targets showed the step, 12 the phenotype gradient and 21 the genotype gradient; modes are not exclusive, and CD46, STEAP1, TIM-1 and cMET appear on more than one axis.

The two targets with approved conjugates in urothelial carcinoma, NECTIN-4 for enfortumab vedotin and TROP-2 for sacituzumab govitecan, and SEZ6, the target of ABBV-706 in neuroendocrine disease, all fall in the third mode.

## Temporal dissociation in an experimental transformation model

In a transformation time course in which TP53 and RB1 are suppressed in every sample from the first timepoint, ADC target expression tracked the emergence of neuroendocrine identity and not the genotype, which was present throughout (Figure 4).

The PARCB system transforms primary human basal cells with a fixed set of alterations including shTP53 and shRB1. Fifty-five samples from 10 donors were analysed with no grouping of timepoints: donors contributed 5 or 6 samples each, so any division into stages would fall at different points in different series. Each donor's series was instead used as its own paired comparison. The neuroendocrine marker score excludes all ADC target genes.

| Target | First timepoint | Last timepoint | Paired change (95% CI) | Donors concordant | Wilcoxon |
| --- | --- | --- | --- | --- | --- |
| NECTIN-4 | +0.30 | -1.09 | -1.39 (-2.29, -0.49) | 10/10 | p = 0.002 |
| TROP-2 | +0.90 | -1.20 | -2.10 (-2.82, -1.38) | 10/10 | p = 0.002 |
| DLL3 | -0.98 | +0.96 | +1.95 (+1.73, +2.17) | 10/10 | p = 0.002 |
| SEZ6 | -1.03 | +0.96 | +1.98 (+1.36, +2.61) | 9/10 | p = 0.004 |

The marker score was negative in all 10 donors at the first timepoint and positive in 8 of 10 at the last, so the paired comparison is conservative: in two donors the final sample was not the most neuroendocrine of its series. The decisive observation is what happens before the programme rises at all. Between the first and second timepoints, where TP53 and RB1 suppression is already complete and the marker score did not increase (-0.98 to -1.13, rising in only 4 of 10 donors), NECTIN-4 rose by +0.48 and did not fall in 9 of 10 donors (p = 0.004), and DLL3 fell further, by -0.31 in 10 of 10 donors (p = 0.002). Both moved opposite to the direction expected if the genotype were driving target loss. TROP-2 is the exception and had already begun to fall (-0.30, 10 of 10 donors).

Within each donor's series, target expression tracked the marker score continuously: median correlations were -0.69 for NECTIN-4 (same sign in 9 of 10 donors), -0.68 for TROP-2, +0.98 for SEZ6 and +0.94 for DLL3 (same sign in 10 of 10 for all three). Attribution to the neuroendocrine programme specifically remains partial, because the marker score and position within the series correlate at 0.757. With both terms in a within-donor model, the gains in SEZ6 (+0.74, p = 1e-07) and DLL3 (+0.59, p = 4e-06) survive adjustment for position while the losses in NECTIN-4 (+0.12, p = 0.6) and TROP-2 (+0.37, p = 0.02 with reversed sign) do not; at 55 samples and that degree of collinearity the two terms are not cleanly separable, and the reversed signs are not interpreted. The model also derives from prostate basal cells rather than urothelium.

## Discussion

### Does ADC target expression vary as a graded function of TP53/RB1 progression?

For most targets, yes; for the ones in clinical use, no. That split is the paper's substance, and it is what makes the negative half interpretable. A null on an instrument of unknown sensitivity says nothing. A null on an instrument that moves 21 of 46 antigens in the same tumours, measured the same way, with effects between 0.10 and 0.52 SD, says that NECTIN-4, TROP-2 and SEZ6 are specifically exempt from a relationship that most of the panel has. The exemption is not a limit of resolution; it is a property of those three antigens.

The gradient assumption was reasonable and is now bounded. TP53/RB1 loss does accumulate with progression and is associated with neuroendocrine transformation; the inference that urothelial targets erode along the way simply does not survive being measured. Two independent constructions of a progression axis, one anchored on genotype and one on neuroendocrine phenotype, both return nothing reproducible for these three.

### Does the TP53/RB1 genotype itself carry the information?

No, and the chain fails at its first link rather than its last. Co-alteration predicted no target in either cohort, with effects above 0.27 SD excluded for NECTIN-4 in the one cohort powered to exclude anything. More tellingly, co-alteration did not predict loss of luminal differentiation either. The proposed mechanism runs from genotype through dedifferentiation to target loss, and the genotype-to-dedifferentiation step is absent. A mechanism missing its first step cannot be rescued by the plausibility of its second.

This also accounts for the discrepancy between a genotype and its expression proxy. An expression score selected to track a genotype absorbs differentiation-state variance the genotype does not carry: the 50-gene axis correlates with the luminal programme at -0.44, co-alteration at -0.12. A target governed by differentiation will therefore appear to decline along such a score while showing nothing against the mutation. Where a progression score and the genotype it proxies disagree, the genotype is the one to believe.

### What governs the three exceptions instead?

Differentiation state, by a margin that leaves little room for anything else. The luminal programme predicted NECTIN-4 at +0.75, +0.72 and +0.50 SD per SD in three cohorts spanning non-muscle-invasive to metastatic disease, every interval far from zero, and TROP-2 at +0.61, +0.55 and +0.53. Against that, any progression effect would have to be an order of magnitude smaller, which is consistent with the intervals reported here.

On top of that continuous dependence sits a discontinuity. Neuroendocrine-like tumours differ from conventional tumours at the same axis position by 1.3 to 5.0 SD in all four targets, and conventional tumours lying further along the axis than the neuroendocrine-like cases themselves carry ordinary expression. The switch is tied to the phenotype, not to a position on any progression scale. The transformation time course makes the same point temporally: TP53 and RB1 are suppressed in every sample from the first timepoint, yet NECTIN-4 rose between the first two timepoints in 9 of 10 donors and DLL3 fell further in 10 of 10, before any neuroendocrine identity appeared.

Published work is consistent with the discontinuity and silent on its cause. Immunohistochemistry in 88 small-cell bladder carcinomas reports membranous Nectin-4 as low or absent with DLL3 overexpressed in high-neuroendocrine tumours, while NECTIN4 amplification persists in 21.9% of cases at a rate comparable to non-neuroendocrine disease; a survey of over 1,400 samples reports TROP2 depleted in the neuroendocrine subtype while correlated with NECTIN4 elsewhere. The present analysis reproduces both transcriptionally, with classification made independent of the antigens measured. That amplification is retained while membranous protein is lost points the same way from the opposite direction: the switch is regulatory rather than a consequence of genomic loss, which is why a genotype-based estimate of progression cannot anticipate it.

### What does the three-mode structure imply for practice?

It converts a single assumption into three design rules. For the 21 genotype-graded antigens, progression state is informative and target expression can reasonably be modelled from it. For the five graded on the phenotype axis, DLL3 foremost, expression can be followed continuously before the switch, which is the property a biomarker-guided trial needs. For the nine that only step, no progression-based enrichment strategy will work, and target assessment has to be contemporaneous with treatment. That the two approved urothelial targets sit in the third mode is the finding with the most direct bearing on sequencing decisions, and it argues against inferring NECTIN-4 or TROP-2 status from stage, line of therapy or mutational profile.

Three observations would falsify or extend this. A non-muscle-invasive series with copy-number genotyping and more than a few dozen co-altered tumours would test whether the gradient seen in UROMOL is real and stage-dependent. Protein-level measurement across the axis in conventional tumours would test whether a transcriptional null conceals a membranous-protein gradient. Serial sampling through transformation would test whether the step observed between tumours corresponds to a switch within one.

## Conclusions

ADC target variation in urothelial carcinoma has three modes, not one. Twenty-one of 46 targets vary along a validated TP53/RB1 progression axis; five vary along a neuroendocrine phenotype axis and also step at the transition; nine step only, with no gradient on either axis.

NECTIN-4, TROP-2 and SEZ6 are in the third group. Their expression is set by luminal differentiation, which predicts them an order of magnitude more strongly than progression does across three cohorts, and it changes abruptly at the neuroendocrine-like phenotype in tumours no further along the axis than their conventional counterparts. The TP53/RB1 genotype predicts neither these targets nor the loss of differentiation it was supposed to act through.

For the two targets with approved conjugates, target status cannot be inferred from stage, line of therapy or mutational profile, and must be measured when treatment is chosen. DLL3 is the exception that can be followed continuously.

## Limitations

**The genotype null rests on one adequately powered cohort.** Only TCGA-BLCA calls TP53/RB1 status from both mutation and copy number, and only TCGA has enough co-altered tumours to bound an effect usefully.

| Cohort | n | Co-altered | Genotype called from | Detectable at 80% power |
| --- | --- | --- | --- | --- |
| TCGA-BLCA | 398 | 67 | Mutation and deep deletion | 0.38 SD |
| IMvigor210 | 341 | 25 | Mutation only (targeted panel) | 0.58 SD |
| UROMOL | 371 | 12 | Mutation only | 0.82 SD |
| UTUC | 32 | 1 | Mutation only | Not informative |

In IMvigor210 and UROMOL, RB1 deep deletions are not captured, so co-alteration is undercounted and the nulls there are partly attributable to misclassification. The upper tract cohort contained a single co-altered tumour and was excluded; no claim about upper tract disease is made.

**One cohort points the other way.** In UROMOL, co-alteration was associated with -0.65 SD of NECTIN-4 (-1.16 to -0.14, p = 0.01) with luminal differentiation adjusted, and the association survived leave-one-out deletion of each of the 12 cases (beta -0.49 to -0.78, p below 0.05 in 11 of 12) and 10,000 permutations (p = 0.023). Co-alteration was also associated with lower luminal score in that cohort (-0.58, -1.16 to +0.01). Twelve cases cannot distinguish a stage-dependent effect from a chance finding among the many comparisons reported here, and the discrepancy is recorded rather than resolved. A non-muscle-invasive series with copy-number data and a larger co-altered subgroup would settle it, and would falsify the central claim if the gradient proved real.

**The neuroendocrine-like arm rests on 12 tumours.** Six per cohort. The effect sizes are large enough to survive that number, but the estimates are correspondingly imprecise and no subgroup analysis within the class is possible.

**The experimental model is not urothelial.** PARCB transforms prostate basal cells, and within it the neuroendocrine marker score and position in the time course correlate at 0.757, so the two cannot be cleanly separated at 55 samples.

**Bulk cross-sectional RNA cannot order events within a tumour.** Every statement here concerns differences between tumours at one time. A step change across groups is consistent with an abrupt switch within a lineage but does not demonstrate one; serial sampling or single-cell data would be required. Expression is also not protein: membranous antigen available to a conjugate is what determines response, and the concordance of these results with published immunohistochemistry in small-cell bladder carcinoma is supportive rather than confirmatory.

**Multiplicity.** Forty-six targets were tested on three tests in two cohorts. Benjamini-Hochberg correction was applied within cohort and class membership required replication, but the UROMOL and PARCB analyses were not corrected across the full set of comparisons reported in this paper.

## Methods

### Cohorts and genotype calling

TCGA-BLCA (2017 cohort, 408 tumours, RSEM expression), IMvigor210 (347 tumours, harmonised TPM), UROMOL (371 non-muscle-invasive tumours) and a 32-tumour upper tract series were used. Expression matrices were converted to log2 scale, with files already on log2 scale detected by their 99.9th percentile and left untransformed. TP53 and RB1 were called altered on any non-silent mutation or, where copy number was available (TCGA only), a deep deletion. IMvigor210 and UROMOL were called from mutation alone. The upper tract cohort contained one co-altered tumour and was not analysed further.

### Consensus classification

Tumours were assigned to consensus molecular classes by nearest-centroid correlation following Kamoun and colleagues, implemented in Python, with assignment requiring a correlation of at least 0.2 to the nearest centroid. Thirteen of the 46 panel genes are present in the published centroids (CEACAM5, ERBB2, F3, GPC3, ITGB6, LY6E, MUC16, NCAM1, NECTIN4, ROR2, SEZ6, SLITRK6, TACSTD2). All 13 were removed and centroids rebuilt from the remaining 844 genes; every classification and phenotype axis reported here uses those endpoint-free centroids. Labels from the full and reduced centroids were compared to confirm that class assignment does not depend on the removed genes.

### Programme scoring

All programme scores use a rank-based single-sample method: genes are ranked by percentile within each sample, the mean rank of the gene set is taken, and the result is z-scored across the cohort. This removes dependence on library depth and makes scores comparable across cohorts on different expression scales. Proliferation is the renormalised sum of z-scored E2F and G2M hallmark scores. The epithelial-content proxy, standing in for unavailable tumour purity estimates, is the rank score of EPCAM, KRT7, KRT8, KRT18, KRT19 and CDH1.

### Axis derivation

The axis was derived in the 398 TCGA tumours not classified as neuroendocrine-like. Each gene was regressed on TP53/RB1 co-alteration with covariates for proliferation, Basal\_squamous, Urothelial\_luminal and Pan-F-TBRS stromal signalling. Basal and luminal programmes are entered as separate covariates throughout this paper; a single basal-minus-luminal difference term constrains the two to one coefficient and cannot absorb luminal variance. Genes were filtered on expression (detected above 1 log2 unit in at least 20% of tumours, SD above 0.3, median above 1 log2 unit), on significance (Benjamini-Hochberg FDR below 0.05, |t| at least 3.5) and on effect size (|beta| at least 0.5 log2 units). Unannotated loci, matched as LOC followed by digits or a terminal pseudogene suffix, were removed, as were 5 genotype genes (TP53, RB1, CDKN2A, CDKN2B, CDKN2B-AS1), the 13 ADC target gene names, and 19 literature-defined terminal neuroendocrine markers. Remaining genes were ranked on |t| alone and the top 25 in each direction retained. No quantity derived from the neuroendocrine-like tumours entered selection or ranking at any point.

### Validation

Out-of-sample performance was estimated by 5-fold cross-validation repeated 5 times, with the full differential-expression and selection procedure rerun inside each training fold, the score standardised using training-fold moments, and the proliferation adjustment fitted on the training fold and applied to the held-out fold. Gene-set size was swept at 10, 25, 50 and 100 genes per direction. Gene-level stability was assessed by reselecting from 200 bootstrap resamples; score-level stability by correlating the final score against scores built from 60 independently reselected gene lists. IMvigor210 served as an external cohort with the gene list fixed from TCGA.

### Target models

Each target was z-scored across its cohort and regressed on the axis of interest among tumours not classified as neuroendocrine-like, under four nested covariate sets: M1 unadjusted; M2 plus proliferation; M3 plus basal and luminal separately; M4 plus stromal signalling and the epithelial-content proxy. M3 is reported unless stated. The phenotype axis is each tumour's z-scored correlation with the endpoint-free neuroendocrine-like centroid. The neuroendocrine-like contrast was estimated two ways: against conventional tumours matched to the five nearest axis scores per case, and as an indicator term in the fully adjusted model across all tumours.

### Mediation and power

Mediation was decomposed with TP53/RB1 co-alteration as exposure, luminal programme score as candidate mediator and target expression as outcome, reporting the genotype-to-mediator path, the mediator-to-outcome path conditional on genotype, and total and direct effects. Minimum detectable effects were computed for a two-sample comparison at 80% power and alpha 0.05 with the observed group sizes; equivalence bounds are read from the confidence limits of the genotype coefficient.

### Experimental time course

PARCB time-course data (GSE240057, log2 upper-quartile normalised, 55 samples from 10 donors) were used as supplied. Donors contributed 5 or 6 samples each, so timepoints were not grouped into stages: any such division would fall at different points in different series. Position within each donor's series was normalised to the interval 0 to 1 and used as a continuous term. The neuroendocrine marker score excludes all ADC target genes. Three analyses were run: a donor-paired comparison of the first against the last sample of each series, by Wilcoxon signed-rank with concordance counted across donors; within-donor correlation between each target and the marker score; and a within-donor regression of each target on the marker score with donor as a fixed effect, repeated with normalised position added, to separate phenotype from elapsed position.

### Code and data availability

All analyses are implemented in Python. The pipeline, the derived gene list, and a verification script that re-derives every number reported here from the processed data are available at \[repository URL to be added at submission\]. Source data are public: TCGA-BLCA and IMvigor210 via cBioPortal, UROMOL from its published supplement, and GSE240057 from GEO.

## References

1. Powles T, Rosenberg JE, Sonpavde GP, Loriot Y, Durán I, Lee JL, et al. Enfortumab vedotin in previously treated advanced urothelial carcinoma. N Engl J Med. 2021;384(12):1125–1135. doi:10.1056/NEJMoa2035807
2. U.S. Food and Drug Administration. FDA grants accelerated approval to sacituzumab govitecan for advanced urothelial cancer. Silver Spring: FDA; 2021, with subsequent withdrawal of the indication in 2024. Available from: https://www.fda.gov/drugs/cancer-approvals/fda-grants-accelerated-approval-sacituzumab-govitecan-advanced-urothelial-cancer
3. Ahn MJ, Cho BC, Felip E, Korantzis I, Ohashi K, Majem M, et al. Tarlatamab for patients with previously treated small-cell lung cancer. N Engl J Med. 2023;389(22):2063–2075. doi:10.1056/NEJMoa2307980
4. Byers LA, Cho BC, Cooper AJ, Chiang AC, Han JY, Furqan M, et al. SEZ6-targeting antibody–drug conjugate ABBV-706 in advanced small cell lung cancer and solid tumors: a phase 1 trial. Nat Med. 2026;32(8):2898–2908. doi:10.1038/s41591-026-04452-0
5. Tenace NP, Colecchia M, Hartmann A, Ponzoni M, Doglioni C, Rauch S, et al. Immunohistochemical stratification of bladder small cell carcinoma reveals two major phenotypes with distinct therapeutic biomarker profiles. Histopathology. 2026 Sep 16. doi:10.1111/his.70284
6. Chou J, Trepka K, Sjöström M, Egusa EA, Chu CE, Zhu J, et al. TROP2 expression across molecular subtypes of urothelial carcinoma and enfortumab vedotin-resistant cells. Eur Urol Oncol. 2022;5(6):714–718. doi:10.1016/j.euo.2021.11.005
7. Robertson AG, Kim J, Al-Ahmadie H, Bellmunt J, Guo G, Cherniack AD, et al. Comprehensive molecular characterization of muscle-invasive bladder cancer. Cell. 2017;171(3):540–556.
8. Kamoun A, de Reyniès A, Allory Y, Sjödahl G, Robertson AG, Seiler R, et al. A consensus molecular classification of muscle-invasive bladder cancer. Eur Urol. 2020;77(4):420–433.
9. Lindskrog SV, Prip F, Lamy P, Taber A, Groeneveld CS, Birkenkamp-Jüngst K, et al. An integrated multi-omics analysis identifies prognostic molecular subtypes of non-muscle-invasive bladder cancer. Nat Commun. 2021;12:2301.
10. Prip F, Lamy P, Lindskrog SV, Strandgaard T, Nordentoft I, Birkenkamp-Demtröder K, et al. Comprehensive genomic characterization of early-stage bladder cancer. Nat Genet. 2025.
11. Mariathasan S, Turley SJ, Nickles D, Castiglioni A, Yuen K, Wang Y, et al. TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells. Nature. 2018;554(7693):544–548.
12. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database hallmark gene set collection. Cell Syst. 2015;1(6):417–425.
13. Beltran H, Prandi D, Mosquera JM, Benelli M, Puca L, Cyrta J, et al. Divergent clonal evolution of castration-resistant neuroendocrine prostate cancer. Nat Med. 2016;22(3):298–305.
14. Zaidi S, Park J, Chan JM, Roudier MP, Zhao JL, Gopalan A, et al. Single-cell analysis of treatment-resistant prostate cancer: implications of cell state changes for cell surface antigen-targeted therapies. Proc Natl Acad Sci U S A. 2024;121(28):e2322203121. doi:10.1073/pnas.2322203121
15. Chen CC, Tran W, Song K, Sugimoto T, Obusan MB, Wang L, et al. Temporal evolution reveals bifurcated lineages in aggressive neuroendocrine small cell prostate cancer trans-differentiation. Cancer Cell. 2023;41(12):2066–2082.e9. doi:10.1016/j.ccell.2023.10.009
16. Chen Z, Peng S, Fu S, Lin S, Su Y, He X, et al. Targeting TPX2-dependent lineage plasticity by CDK4/6 inhibition reverses therapy resistance in neuroendocrine bladder carcinoma. Cell Rep Med. 2026;7(4):102712. doi:10.1016/j.xcrm.2026.102712
17. Yu K, Chen J, Chu YY, Nair S, Crupi E, Hasanov E, et al. A spatial atlas of muscle-invasive bladder cancer reveals lineage-specific vulnerabilities and immune architecture. Cancer Discov. 2026;16(10):2037–2059. doi:10.1158/2159-8290.CD-26-0099
18. Sun J, Jin K, Ding Y, Wu Y, Zhang L, Su X, et al. Proliferative ecotype determines lethal prognosis and therapeutic benefit in urothelial carcinoma. Cancer. 2026;132(13):e70515. doi:10.1002/cncr.70515
19. Zhang T, Zhang X, Qian L, Hu C, Li J. Molecular and immune characteristics of neuroendocrine bladder carcinoma — implications for diagnosis, prognosis, and therapy: a review. Biomol Biomed. 2025;26(5):711–719. doi:10.17305/bb.2025.13151
