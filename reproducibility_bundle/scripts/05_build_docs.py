from word import *
from scores import S
from verify import refresh
import shutil
refresh()
t=read('Table_1_clinical_baseline');m=read('meta');l=read('locked');til=read('til');a=read('Table_S1_overlap_audit');nested=read('Table_S2_nested');sub=read('Table_S3_subtype_stratification');cor=read('Table_S4_collinearity_vif');cox=read('Table_S5_survival');moc=read('module');sc=read('single_cell');nb=read('gse163882_recalib_dca');refs=read('citation_verification')
def meta(ref='ERHER',s='NNLS',co='Common'):return m[(m.ref==ref)&(m.score==s)&(m.cohort==co)].iloc[0]
def lock(ref,case='locked'):return l[(l.ref==ref)&(l.case==case)].iloc[0]
C=lock('C');I=lock('CI');J=lock('CIP');T=til.iloc[0];U=lock('C','unique_suffix');E=meta();A=meta(co='REML')
def gain(ref,mode='locked'):return nb.query('ref==@ref and mode==@mode and threshold==0.3').iloc[0]
def mod(g):return moc.loc[moc.group==g,'mean'].iloc[0]
def gene(g):return sc[sc.gene==g].sort_values('mean',ascending=False).iloc[0].group
def pct(x):return 'NR' if pd.isna(x) else f'{100*x:.1f}'
codes='C denotes age, ER and HER2 in the principal and locked cohorts. I and P denote reconstructed immune and proliferation scores. CI, CP and CIP add the indicated scores to C. M19 and M16 denote the full and trimmed rank scores.'
start('Does an M1-like expression score improve prediction of pathological complete response to neoadjuvant chemotherapy in breast cancer?','Research article')
para('A retrospective incremental-value benchmark with external evaluation')
para('[HUMAN_FILL: author list, degrees and affiliations]\nCorrespondence to Zhiqiang Guo, Fenyang Hospital, Fenyang, Shanxi, China. [HUMAN_FILL: email and postal address]')
h('Abstract')
para('Background. In pretreatment breast biopsies, macrophage-associated transcripts may reflect immune infiltration more broadly. We asked how the estimated contribution of an M1-like score changes with the choice of comparator.')
para(f'Methods. We audited historical microarrays, pooled receptor-adjusted associations across {int(E.n)} records and transported frozen logistic models from GSE25066 to GSE163882. The primary prediction contrast was the paired change in area under the receiver operating characteristic curve (AUC) after adding a within-sample rank score. We also evaluated digital lymphocyte density using repeated cross-validation in GSE123845.')
para(f'Results. The random-effects odds ratio per standard deviation of the deconvolution score was {ci(A)}. In external evaluation ({ratio(C)} responses), adding the rank score changed AUC by {ci(C,"delta_auc")} over clinical predictors and {ci(I,"delta_auc")} after inclusion of an immune score. With both immune and proliferation scores, Brier error changed from {J.base_brier:.3f} to {J.plus_brier:.3f}. Against the histology reference ({ratio(T)} responses), the AUC change was {ci(T,"delta_auc")}. Parentheses give 95% intervals for effect estimates.')
para('Conclusions. The gain over age and receptor status diminished substantially with grade. A transcriptomic immune comparator accounted for most of this gain. The histology comparison remained imprecise, and absolute risk transport requires further evaluation.')
para('Keywords   Breast cancer · Neoadjuvant chemotherapy · Macrophages · Calibration · Incremental value')
page();h('1  Introduction')
para('Pathological complete response (pCR) after neoadjuvant chemotherapy carries prognostic information in breast cancer, with substantial variation across subtypes [1]. An expression marker associated with pCR may nevertheless add little to information already present in a biopsy. A clinical model and an immune-rich molecular model pose different benchmarks for the same marker.')
para('Bulk deconvolution can estimate similarity to reference profiles [2]. Interferon-responsive transcripts can also arise from several cell populations. We evaluated whether an M1-like feature improved prediction beyond routinely annotated clinical variables, transcriptional immune activity, proliferation and image-derived lymphocyte density. We separated association estimates from prospective uses of predicted probabilities.')
h('2  Methods')
h('2.1  Design and records',2)
para('We used pretreatment profiles and deposited binary response labels from five historical GEO series [3–7]. We matched GSM identifiers and normalized CEL basenames in priority order (GSE25066, GSE32646, GSE41998, GSE20194, GSE20271). We retained the first record with known outcome. The first three series formed the principal analysis. The outcome was the source study’s pCR assessment after treatment. Uniform central pathology review and assessor blinding could not be established. No missing outcome was assigned to residual disease.')
para('We used complete records for each comparison and all eligible observations without a prospective sample size calculation. ER denotes estrogen receptor status. GSE25066 used its ERBB2 expression indicator as a HER2 proxy, GSE32646 used FISH and GSE41998 used the study classification. HR positivity required ER or progesterone receptor positivity. Triple negativity required negative HR and HER2 or the trial definition. Table 1 gives study roles and missingness.')
h('2.2  Features and comparators',2)
para(f'We collapsed uniquely mapped probes by the within-sample median. Nonnegative least squares (NNLS) used {int(read("Table_S0_gene_signatures").groupby("panel").included.sum()["NNLS"])} shared LM22 genes on the linear scale. We normalized the M1 coefficient by the sum of fitted coefficients. This is a relative expression feature. We separately computed a weighted rank score (M19), a trimmed version (M16), and approximations of GeparSixto immune and PAM50 proliferation panels [8,9]. Table S0 specifies membership. No feature selection used pCR.')
para('We fitted separate logistic models per cohort and estimated the odds ratio (OR) per within-cohort standard deviation (SD). The initial models adjusted for ER and HER2 and assessed an M1-by-ER interaction. '+codes+' BrighTNess and I-SPY2 used trial-specific predictors available in the deposits [10,11].')
h('2.3  Validation and uncertainty',2)
para(f'We fitted models on {int(C.training)} GSE25066 records and applied them to pretreatment FFPE RNA sequencing profiles in GSE163882 (GEO accession and related classifier report [12]). Rank scores used the shared gene universe. We froze all slopes, intercepts and scaling parameters. Known stage IV disease was excluded. In GSE123845 [13], we added M19 to age, ER, HER2 and log-transformed digital tumour-infiltrating lymphocyte (TIL) density. The histology models were internally validated in that cohort.')
para('Inverse-variance pooling used common effects and restricted maximum likelihood (REML) with modified Hartung–Knapp intervals [14]. We used paired ten-fold validation for historical and trial comparisons, stratified bootstrap intervals conditional on frozen predictions for external evaluation, and repeated five-fold validation with grouped bootstrap refitting for TIL. We examined calibration-in-the-large with an offset and slope with a free intercept. A separate intercept update used external outcomes. Decision curves assessed a hypothetical action triggered by high predicted pCR [21].')
para('Exploratory analyses examined subtype interactions, overall and disease-free survival in TCGA-BRCA [15], and cellular expression in the Wu atlas [16]. We used TRIPOD and REMARK as reporting guides [17,18]. The analysis used Python with SciPy, NumPy and statsmodels [19,20,22] and an independent base R (R Core Team, R Foundation for Statistical Computing, Vienna) calculation of pooled estimates. The study was retrospective and unregistered. Supplementary Methods specify resampling and scoring.')
h('3  Results')
h('3.1  Audit and association',2)
para(f'Of {a.known.sum():,} records with known response, {a.keep.sum():,} remained after duplicate removal. The principal series had {int(E.events)} responses among {int(E.n)} complete records (Figure 1 and Table S1). The common-effect NNLS OR was {ci(E)}. Its REML estimate was {ci(A)} (Figure 2). The REML interaction OR was {ci(meta("interaction",co="REML"))}.')
q=cor.query("feature=='M16'").iloc[:3]
para(f'Adding both comparator scores changed the common-effect M19 OR from {ci(meta("C","M19"))} to {ci(meta("CIP","M19"))} (Figure 3). Even after removing CD80, CXCL9 and IDO1, Spearman correlations with the immune comparator ranged from {q.Imm.min():.2f} to {q.Imm.max():.2f} in the principal series (Figure S1).')
br=nested.query("cohort=='GSE164458' and score=='M19'").set_index('ref')
para(f'In BrighTNess the M19 OR changed from {ci(br.loc["C"])} to {ci(br.loc["CIP"])}. The two I-SPY2 strata had few responses and incomplete panel coverage. Their estimates are descriptive (Table S2 and Figure S2).')
h('3.2  Frozen model performance',2)
para(f'In GSE163882, clinical-model AUC changed from {C.base_auc:.3f} to {C.plus_auc:.3f}. The corresponding changes in AUC were {ci(I,"delta_auc")} with immune adjustment and {ci(J,"delta_auc")} with both molecular comparators (Table 2). With both comparators, calibration-in-the-large was {ci(J,"base_citl")} before and {ci(J,"plus_citl")} after adding M19. Corresponding slopes were {ci(J,"base_slope")} and {ci(J,"plus_slope")}.')
para(f'Updating only the intercept reduced the joint model’s Brier error from {J.plus_brier:.3f} to {gain("CIP","updated").plus_brier:.3f} with M19 and from {J.base_brier:.3f} to {gain("CIP","updated").base_brier:.3f} without it. At a 30% threshold the frozen net benefit difference was {gain("C").gain:+.3f} for C, {gain("CI").gain:+.3f} for CI and {gain("CIP").gain:+.3f} for CIP (Figure 4). These are illustrative comparisons with no prespecified treatment rule.')
para(f'Keeping a single record per distinct sample-title suffix retained {int(U.n)} records and gave a clinical-reference AUC change of {ci(U,"delta_auc")}. Subtype interaction tests for M19 with the clinical reference yielded P = {sub.interaction_p.iloc[0]:.4f} in the principal series and P = {sub.interaction_p.iloc[6]:.3f} externally (Table S3 and Figure S3).')
h('3.3  Histology and cellular context',2)
para(f'The adjusted M19 OR with TIL density was {ci(T)}. Repeated validation gave an AUC change of {ci(T,"delta_auc")} and a Brier change of {ci(T,"delta_brier")} (Figure 5). Adding immune activity to the reference yielded an AUC change of {ci(til.iloc[1],"delta_auc")}.')
para(f'In GSE163882, the M19–immune correlation was {cor[(cor.cohort=="GSE163882")&(cor.feature=="M19")].Imm.iloc[0]:.2f} (Table S4). In TCGA, age- and stage-adjusted hazard ratios per SD of M19 were {ci(cox.iloc[1],"HR")} for overall survival and {ci(cox.iloc[5],"HR")} for disease-free survival (Table S5 and Figure S4).')
para(f'Mean module expression was {mod("Macrophage"):.3f} in non-LAM macrophages, {mod("LAM"):.3f} in lipid-associated macrophages (LAM), {mod("Other myeloid"):.3f} in other myeloid cells and {mod("Malignant"):.3f} in malignant epithelium. The atlas groups with the highest mean CXCL9 and IDO1 expression were {gene("CXCL9")} and {gene("IDO1")}, respectively (Figure S5).')
h('4  Discussion')
para('The estimated gain depended on which information was already available. A rank-based feature improved discrimination against a short clinical reference in a different assay setting. Once transcriptional immune activity was represented, the remaining AUC differences were small. The discrepancy between the TIL-adjusted OR and its cross-validated prediction contrast illustrates why an association alone cannot establish incremental performance.')
para('CXCL9 and IDO1 respond to interferon-γ signalling [23], while CD80 reflects antigen-presenting cell activity. Removing shared genes left a strong correlation with the immune comparator. One explanation is coordinated chemokine expression, lymphocyte recruitment and myeloid activation within inflamed tumours. The atlas shows how several cellular sources can contribute to a bulk signal. It cannot establish a causal pathway or assign the response association to a specific macrophage state.')
para(f'Including grade in the clinical model substantially reduced the apparent incremental discrimination. The AUC changes were {ci(lock("C","M16"),"delta_auc")} using M16, {ci(lock("C","grade"),"delta_auc")} with grade and {ci(lock("C","known_stage"),"delta_auc")} after excluding unknown stage. These comparisons do not address the effect of unmeasured treatment differences.')
para('The external model underestimated average response. Changes in disease mix, treatment exposure, receptor measurement and RNA processing could each affect calibration. The intercept update reuses outcome information and its apparent improvement needs independent evaluation. Decision curves depend on which action follows the prediction and how its harms are valued. No treatment selection rule was tested.')
para('Limitations include heterogeneous pCR definitions, incomplete treatment and grade annotation, a molecular HER2 proxy, and possible patient overlap despite array deduplication. The clinical reference omits staging variables. The marked attenuation with grade also cautions against interpreting the clinical-only comparison as a gain over comprehensive routine assessment. The short trial panels and small strata limit comparability. Only three cohorts contributed to pooling. External intervals condition on the training fit. The TIL comparison has limited precision. Exploratory comparisons used no multiplicity correction. Neither TCGA nor the atlas validates pCR prediction.')
h('5  Conclusion')
para('A clinical-only benchmark overstated the additional discrimination available once tumour immune transcription was known. The residual gain over digital histology remains uncertain. Independent evaluation with a harmonized clinical reference and a specified decision is needed before clinical use.')
h('6  Declarations')
para('Public deidentified data are listed in Table 1 and the Supplement. The local reproducibility package includes scripts, model parameters and file hashes. [HUMAN_FILL: persistent repository URL, access conditions and release date]')
for k in ['Ethics review or exemption and consent basis','Consent for publication','Funding and sponsor role','Competing interests','Author contributions and accountability','Acknowledgements and AI-use disclosure']:para('[HUMAN_FILL: '+k+']')
h('References')
for i,r in refs.fillna('').iterrows():
 vol=str(r.volume).replace('.0','');pp=(':'+str(r.pages)) if r.pages else ''
 para(f'[{i+1}] {r.authors}. {r.title.rstrip(".")}. {r.journal}. {r.year}'+(', '+vol if vol else '')+pp+'. doi:'+r.doi+('. GEO GSE163882.' if i==11 else '.'))
page();h('Table 1. Baseline characteristics')
table(['Series','Role','pCR / n','pCR %','Age, median (IQR)','ER+ %','HER2+ %','TNBC %','Grade %'],[[r.cohort,r.role,ratio(r),pct(r.rate),f'{r.median:.1f} ({r.q1:.1f}–{r.q3:.1f})' if pd.notna(r.median) else 'NR',pct(r.ER),pct(r.HER2),pct(r.TNBC),pct(r.grade)] for r in t.itertuples()],[1.45,1.4,1,.75,1.55,.7,.9,.9,.8],7.6)
para('Grade denotes availability. NR denotes unavailable information. Trial subtypes use study labels. GSE25066 uses ERBB2 as a proxy. The cohorts have distinct roles and should not be summed.')
frame(t,['cohort','platform','specimen'],['Series','Platform','Specimen or preservation'],[1,1.6,2.1])
h('Table 2. Change in performance with M19')
table(['Reference','pCR / n','AUC before','AUC after','ΔAUC (95% CI)','ΔBrier (95% CI)'],[[r.ref,ratio(r),f'{r.base_auc:.3f}',f'{r.plus_auc:.3f}',ci(r,'delta_auc'),ci(r,'delta_brier')] for _,r in read('Table_2_performance').iterrows()],[1,.95,.82,.82,2,2],8)
para(codes+' The first four rows are frozen evaluations. The remaining rows are repeated internal validation with digital TIL density. IHC uses age, subtype and density. Differences equal extended minus reference performance.')
for i,cap in enumerate(['Study design and overlap audit|Arrows denote successive restrictions. An array identifier cannot exclude a repeat biopsy.','Association with pCR|Numbers in parentheses are pCR events and records. Diamonds show inverse-variance and modified Hartung–Knapp estimates.','Nested benchmarks|'+codes+' Panel A uses common effects. Panel B uses paired bootstrap intervals.','Calibration and decision curves|Points are equal-frequency groups. The updated curves reuse the evaluation outcomes. All and the zero line denote action for all or none. '+codes,'Histology benchmark|Panel A gives unpenalized ORs. Panel B shows average paired AUC changes with bootstrap refitting. IHC retains nonbinary HER2 records.'],1):fig(i,cap)
end('Manuscript_v5')
start('Supplementary material','Methods and analyses')
h('Supplementary Methods')
h('M1  Record linkage and phenotype definitions',2)
para('We lowercased CEL filenames and stripped the GSM prefix, path and gzip extension. We also matched original GSM accessions. Only explicit Yes/No codes qualified in GSE41998. We used pCR versus RD or nCR in the other historical series. GSE163882 sample codes before the colon linked the TPM columns. The full title suffix provided an exploratory duplicate key. Repeated suffixes do not prove patient identity. We retained the first record per suffix for sensitivity analysis.')
d=cli('s163882');d2=cli('s123845')
para(f'We retained {d.stage.isna().sum()} records with unknown stage for the primary frozen evaluation. Histological grades outside I–III were treated as missing. In GSE123845, T1 identified baseline. The deposited pcr_status code 0 indicated response, consistent with tumour size and the absence of T3 specimens among these records. Of {len(d2)} matched profiles, {d2.her.isna().sum()} had nonbinary HER2. Count divided by analysed area times one million reproduced reported TIL density to a maximum absolute discrepancy of {d2.error.max():.2g}. We used log(1 + density). The all-record analysis substituted four-level IHC subtype for ER and HER2.')
h('M2  Expression processing and rank definition',2)
para('GPL96, GPL570 and GPL571 annotations supplied gene symbols. We excluded ambiguous mappings and took the median within sample and gene. For NNLS we exponentiated log2 measurements after aggregation and retained linear intensities in GSE20271. We used TPM directly in the two sequencing validation cohorts. The sum-normalized NNLS coefficient estimates similarity to the LM22 M1 profile and does not implement CIBERSORT. LM22 coverage varies in secondary datasets.')
bg=mat(25066).index
para(f'Historical scores used {len(bg)} shared symbols. One-to-one HGNC assignments mapped Ensembl identifiers in GSE163882. Intersections with the development platform contained {len(bg.intersection(mat(163882).index))} genes for frozen transport and {len(bg.intersection(mat(123845).index))} for histology. Given ascending within-sample midranks r and background size N, the score was the mean hit rank weighted by r raised to 0.25 minus the unweighted mean non-hit rank, divided by N. We ranked the comparator panels for the frozen and histology analyses. For historical and trial analyses we averaged their deposited log-scale expression.')
h('M3  Models and resampling',2)
para('Logistic association models used unpenalized maximum likelihood, Wald intervals and continuous predictors. Common weights were inverse sampling variances. REML weights included the estimated between-study variance. Modified Hartung–Knapp variance was max(1, QRE/(k−1)) divided by the sum of random weights. Intervals used the t distribution with k−1 degrees of freedom. Independent base R and Python optimizations checked point estimates and limits.')
para('Trial C differs from the clinical reference because age was unavailable. BrighTNess used planned arm, pretreatment nodal category and planned AC schedule. I-SPY2 used the deposited MP indicator within the Paclitaxel arm, stratified by HR among HER2-negative cases. FCGR1A was absent on the combined platform. M19 and M16 there designate reduced 18- and 15-gene variants. Two TNBC profiles lacked CXCL9 or IL6 and were excluded consistently. We used available background ranks and complete LM22 rows. Trial comparisons are exploratory.')
para('Cross-validation used paired stratified folds and pooled out-of-fold predictions within each repeat. Histology estimates average the metrics across 20 repeats. The ridge penalty was 0.5 times the squared standardized slope norm divided by two, added to the summed negative log likelihood. Training-fold variance weights implement standardization algebraically with a free intercept. In each stratified bootstrap sample, all copies of a record stayed in the same fold. We ran five repeats of five folds per sample, with 800 resamples for the primary model and 250 per sensitivity. Intervals use percentile limits.')
para('Frozen models used unpenalized regression, development means and sample SDs. External AUC and Brier changes used identical stratified draws for both predictions in 2,000 resamples. Calibration-in-the-large is the intercept fitted with logit(p) as an offset. The calibration slope comes from regression on logit(p) with a free intercept. The updated model adds the estimated offset intercept to the frozen logit. Net benefit equals TP/n minus FP/n times threshold odds. Thresholds run from 10% through 60% at one-point increments. Updated performance is apparent.')
para('Subtype associations adjusted for age, ER where variable, cohort indicators in the pooled analysis, and the immune comparator as indicated. The interaction P value tests two product terms by likelihood ratio. Subgroup changes use fixed out-of-fold or transported probabilities and 2,000 stratified resamples. We did not re-estimate prediction models by subtype. VIFs use the diagonal of the inverse Pearson correlation matrix. Spearman correlations describe monotone dependence.')
h('M4  Biological analyses',2)
para('For TCGA-BRCA we retained primary tumour RSEM profiles, positive follow-up and available event indicators. We fitted separate Cox models with Efron ties, with and without age and ordinal AJCC stage. Survival models address different endpoints. In the Wu atlas, we accumulated library counts in sparse matrix blocks and retained only signature rows. We averaged log(1 + 10,000 × counts/library size) across the signature. Detection means any positive count. We separated LAM annotations from other macrophages and pooled the indicated broad lineages, excluding normal epithelium and perivascular cells. Cell-weighted means are descriptive. Donor means illustrate variation without treating cells as independent replicates.')
page();h('Table S0. Signature definitions')
for k,genes in S.items():para(k+'   '+', '.join(genes))
para('GBP5 and NUF2 lacked shared historical coverage. CD274 was unavailable on GPL96 and GPL571. IGKC was measurable in the principal series but absent from the GSE123845 matrix. The ten-gene immune panel therefore uses the cross-study intersection. CR2 denotes CD21. M16 removes CD80, CXCL9 and IDO1.')
gs=read('Table_S0_gene_signatures');genes=gs[(gs.panel=='NNLS')&gs.included].gene.tolist()
h('LM22 input symbols',2)
for i in range(0,len(genes),100):para(', '.join(genes[i:i+100])).runs[0].font.size=Pt(8)
page();h('Table S1. Historical overlap and outcome audit')
a['excluded']=a.known&~a.keep
b=a.groupby('cohort').agg(total=('gsm','size'),known=('known','sum'),repeat=('excluded','sum'),retained=('keep','sum'),complete=('complete','sum'),conflicts=('conflict','sum')).reset_index()
frame(b,list(b),width=[1.5,1,1,1,1,1,1])
para('Complete denotes retained records with both receptor fields. Repeats are assigned to the lower-priority series. File Table_S1_overlap_audit.csv gives all array identifiers and matches.')
x=read('secondary');frame(x.query("ref in ['ERHER','clinicalHER'] and score=='NNLS'"),['cohort','n','events','OR','lo','hi'],width=[1.5,1,1,1,1,1])
para('Sensitivity estimates use the residual unique records for the two lower-priority series. clinicalHER denotes the clinical HER2 field of GSE25066.')
frame(x[x.ref=='transport'],['cohort','score','n','events','auc','brier'])
para('Transport from GSE25066 to historical cohorts. The label her indicates ER plus HER2 and NNLS adds the relative M1 coefficient.')
for i,(name,z) in enumerate(nested.groupby('cohort',sort=False)):
 if i%2==0:page()
 h('Table S2. '+name+' · nested comparisons',2)
 table(['Ref','Added','OR (95% CI)','AUC ref','AUC plus','ΔAUC','ΔBrier'],[[r.ref,r.score,ci(r),f'{r.base_auc:.3f}',f'{r.plus_auc:.3f}',f'{r.delta_auc:+.3f}',f'{r.delta_brier:+.3f}'] for _,r in z.iterrows()],[.65,.8,1.9,1,1,.9,.9])
 para(f'{ratio(z.iloc[0])} responses. C used {z.covars.iloc[0]}. Trial-specific panel differences are detailed in M3.').runs[0].font.size=Pt(9)
page();h('Table S2 continued. Frozen model evaluation')
for mode in ['base','plus']:
 h('Reference' if mode=='base' else 'Reference plus M19',2)
 table(['Ref','AUC','Brier','Calibration intercept','Calibration slope'],[[r.ref]+[ci(r,mode+'_'+k) for k in ['auc','brier','citl','slope']] for _,r in l.iloc[:4].iterrows()],[.55,1.7,1.7,1.7,1.7],7.7)
h('Sensitivity analyses',2)
table(['Analysis','Ref','pCR / n','ΔAUC (95% CI)','ΔBrier (95% CI)'],[[r['case'],r.ref,ratio(r),ci(r,'delta_auc'),ci(r,'delta_brier')] for _,r in l.iloc[4:].iterrows()],[1.3,.6,.9,1.95,1.95],8)
para('Grade uses matched complete records. Known stage removes unknown stage. M16 substitutes the trimmed score. Unique suffix retains the first sample per distinct suffix. All models retain development scaling.')
page();h('Table S2 continued. Frozen prediction equations')
para('For each model sum the intercept and coefficient times (value − mean)/SD for each predictor. Apply inverse logit. The mean and SD belong to GSE25066. Plus indicates M19 inclusion. The full-precision equations including sensitivities are in coefficients.csv.')
co=read('coefficients').query("case=='locked'").copy()
for k in ['mean','sd','coef']:co[k]=co[k].map(lambda v:'—' if pd.isna(v) else f'{v:.7f}')
frame(co,['ref','plus','index','mean','sd','coef'],['Ref','Plus','Term','Mean','SD','Coefficient'],size=7.5)
page();h('Table S3. Subtype analysis')
table(['Source','Ref','Subtype','pCR / n','OR (95% CI)','ΔAUC (95% CI)','P int.'],[[r.source,r.ref,r.subtype,ratio(r),ci(r),ci(r,'delta_auc'),f'{r.interaction_p:.4f}'] for _,r in sub.iterrows()],[1,.5,1,.8,1.7,2,.7],7.6)
para('The interaction test is shared across subtypes for each source and reference. AUC intervals condition on existing predictions. Small groups and correlated biomarkers can produce unstable ORs.')
page();h('Table S4. Spearman correlations and variance inflation')
cor['single']=cor.iloc[:,-1]
frame(cor,['cohort','feature','NNLS','M19','M16','Imm','Pro','til','VIF','single'],['Series','Score','NNLS','M19','M16','Imm','Pro','TIL','VIF','VIF*'],[1.4,1,.8,.8,.8,.8,.8,.8,1,.8],7.5)
para('VIF includes all listed features jointly, including the highly overlapping M19 and M16. VIF* includes only one M1 feature alongside immune and proliferation scores and log-transformed density where available. Interpret the latter for incremental models. Dashes indicate inapplicable values.')
page();h('Table S5. Exploratory survival and cellular context')
frame(cox,list(cox),width=[1,1,1.6,1,1,1,1,1,1])
para('HR is the hazard ratio per SD. Columns lo and hi give 95% confidence limits. The adjusted set may differ because of missing covariates.')
frame(moc,list(moc),width=[1.7,1,1,1,1,1])
para('Module summaries use cells in the selected compartments. Fraction is the proportion with any detected signature gene.')
for k in ['fraction','mean']:
 page();h('Table S5 continued. Gene-level '+('detection fractions' if k=='fraction' else 'means'))
 z=sc.pivot(index='gene',columns='group',values=k).reset_index();frame(z,list(z),width=[1.1,1,1,1,1.35,1,1.2,1],size=7.7)
for i,cap in enumerate(['Collinearity|Heat maps show Spearman correlations. Bar lengths show joint VIFs on a logarithmic scale. See Table S4 for single-feature diagnostics.','Trial benchmarks|Adjusted ORs for rank M1. Trial references and incomplete panel coverage are defined in M3. Table S2 gives paired AUC contrasts.','Subtype comparisons|ORs and paired AUC differences by subtype. External ORs are descriptive fits. External probabilities remained frozen.','Survival in TCGA-BRCA|Cox model estimates with Wald intervals. OS denotes overall survival and DFS disease-free survival.','Single-cell expression|Area scales with the fraction expressing each gene. Colours show cell-level means within compartments. Each point in B represents a donor with observed cells in that group. Red segments mark medians.'],1):fig('S'+str(i),cap)
end('Supplementary_Material')
start('TRIPOD reporting checklist','Author review')
para('Development and external evaluation of incremental models. Section numbers refer to the main manuscript, M1–M4 to Supplementary Methods. This is a reporting audit. Items needing source or author input remain open.')
items="""1|Title|Title|Design, outcome and target population named
2|Abstract|Abstract|Data, methods, results and implications
3a|Medical context|1|Pretreatment response prediction
3b|Objectives|1|Association and incremental evaluation
4a|Data source|2.1–2.3, Table 1|Retrospective GEO and trial profiles
4b|Dates|2.1|Open. Verify original recruitment windows and outcome dates
5a|Setting|Table 1, references 3–13|Study roles and specimens available. Verify centre details
5b|Eligibility|2.1, M1, M3|Known outcome and complete-case rules
5c|Treatment|M3, references 3–13|Partial. Regimen details vary by source
6a|Outcome|2.1, M1|Source pCR after treatment. No uniform central definition
6b|Blinding|2.1|Assessment blinding unavailable
7a|Predictors|2.2, M1–M3, S0|Baseline annotations and expression transformations
7b|Blinding|2.1–2.2|Original blinding unknown. Fixed panels
8|Sample size|2.1, Tables 1 and S1|All eligible data. No prospective calculation
9|Missing data|2.1, M1, M3|Analysis-specific exclusions and sensitivity sets
10a|Handling predictors|2.2, M2–M3|Continuous predictors, scale and transformations
10b|Model building|2.2–2.3, M3|Fixed models and paired internal validation
10c|Prediction calculation|M3, S2|Frozen equations and coefficient file
10d|Performance|2.3, M3|Discrimination, calibration, error and net benefit
10e|Updating|M3, 3.2|Separate offset intercept update
11|Development versus validation|Table 1, 2.1, M2|Specimen, receptor and platform differences
12|Participant flow|Figure 1, S1, M1|Available records. Original recruitment losses unavailable
13a|Participant characteristics|Table 1, S1|Available baseline variables and grade coverage
13b|Comparison of datasets|Table 1, 4|Case mix and assay transport
14a|Numbers and events|Tables 1, 2, S2 and S3|By comparison
14b|Unadjusted associations|2.2|No univariable screening for model selection
15a|Model specification|S2, coefficients.csv|All frozen models. Repeated CV has no single final fit
15b|Use|S2|Logistic equation for research replication
16|Performance and uncertainty|Table 2, S2, Figures 3–5|Paired intervals for primary comparisons. Trial estimates descriptive
17|Updated performance|3.2, Figure 4|Apparent Brier and decision curves, no further validation
18|Limitations|4|Heterogeneity, precision and missing predictors
19a|Validation interpretation|3.2, 4|Calibration and assay shifts
19b|Overall interpretation|4–5|Comparator-dependent discrimination
20|Implications|4–5|No clinical decision rule established
21|Supplementary resources|6, Supplement|Open. Persistent archive URL needed
22|Funding|6|Open. Author declaration required"""
table(['Item','Topic','Location','Status or evidence'],[s.split('|') for s in items.splitlines()],[.55,1.65,1.65,3.4],8.5)
end('TRIPOD_Checklist')
start('REMARK reporting audit','Author review')
topics=['Objectives and marker hypothesis','Eligibility and patient sources','Treatment selection and regimens','Specimen handling and preservation','Assay protocols and quality control','Study design and sample selection','Endpoints','Variables considered','Sample size','Statistical methods','Marker scaling and cut points','Flow and missing records','Baseline characteristics','Marker relationships','Univariable survival','Multivariable survival','Adjustment sets','Sensitivity analyses','Interpretation and limitations','Future evaluation']
locs=['1','2.1, M1','M3, source reports','Table 1, M2','M2, source reports','2.1','2.1, M4','2.2, M3','2.1','M3–M4','M2–M3','S1, Figure 1','Table 1','S4, Figure S1','Table S5','Table S5','M4','S2–S4','4','5']
table(['Item','Topic','Location','Comment'],[[i,k,v,'Verify source reports for unavailable details' if i in [2,3,4,5,7,12] else 'Exploratory survival only' if i in [15,16,17] else 'Addressed in cited section'] for i,(k,v) in enumerate(zip(topics,locs),1)],[.55,2.2,1.5,2.7])
end('REMARK_Checklist')
(M/'HUMAN_TODO.md').write_text("""# Author review before submission

- [HUMAN_FILL: confirm all authors, order, affiliations, correspondence address, ORCID and consent to submit.]
- [HUMAN_FILL: institutional determination on public-data research, consent basis and data-use terms. Verify LM22 redistribution rights before release.]
- [HUMAN_FILL: contributions, conflicts, funding, sponsor role, acknowledgements and AI-use disclosure.]
- [HUMAN_FILL: verify original recruitment dates, centres, specimen preservation, regimen details and pCR definitions against the cohort reports. Review all open checklist items.]
- [HUMAN_FILL: resolve repeated GSE163882 title suffixes with the submitters if possible. Confirm the Chen publication link separately from the secondary article indexed by GEO.]
- [HUMAN_FILL: independent statistical review of the ERBB2 proxy, TIL outcome coding, trial adaptations and decision thresholds. Check the cross-platform immune panel against the target assay.]
- [HUMAN_FILL: select journal, review page layout and reference style, deposit permissible code and data with a persistent URL and obtain final author approval.]
""",encoding='utf8')
for src in [M/'Manuscript_v5.docx',M/'Supplementary_Material.docx']+[R/(s+'.csv') for s in ['v4_reproduction_diff','citation_verification','Table_1_clinical_baseline','Table_2_performance','Table_S3_subtype_stratification','Table_S4_collinearity_vif','gse163882_recalib_dca']]:
 shutil.copy2(src,'for_gemini_review')
check('manuscript',M.iterdir())
