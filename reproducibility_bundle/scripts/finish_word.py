from pathlib import Path
from docx import Document
from docx.shared import Inches,Pt
from docx.oxml.ns import qn
import pandas as pd,re,shutil
from PIL import Image
M=Path('manuscript');R=Path('results')
def put(p,s):
 if not p.runs:p.add_run()
 p.runs[0].text=s
 for r in p.runs[1:]:r.text=''
def embed(d,i,n):
 im=d.inline_shapes[i];f=Path(f'figures/Figure_{n}_final.png')
 rid=im._inline.xpath('.//a:blip')[0].get(qn('r:embed'))
 d.part.related_parts[rid]._blob=f.read_bytes()
 with Image.open(f) as img:im.height=int(im.width*img.height/img.width)
def blocks(start,stop,s):
 lines=s.split('\n\n')
 for p,x in zip(P[start:stop],lines):put(p,x)
 for x in lines[stop-start:]:P[stop].insert_paragraph_before(x)
def page(p):p.paragraph_format.page_break_before=True
def save(d,name):
 for im in d.inline_shapes:
  if im.height>Inches(7.25):
   im.width=int(im.width*Inches(7.25)/im.height);im.height=Inches(7.25)
 for p in d.paragraphs:
  if p._p.xpath('.//a:blip'):p.alignment=1
  if p.text.startswith('5  Conclusion'):p.paragraph_format.keep_with_next=True
  if p.text.startswith('A clinical-only benchmark'):p.paragraph_format.keep_together=True
 for p in list(d.paragraphs):
  if p._p.xpath('./w:r/w:br[@w:type="page"]'):
   nxt=p._p.getnext()
   if nxt is not None and nxt.tag==qn('w:p'):
    from docx.text.paragraph import Paragraph
    page(Paragraph(nxt,d));p._p.getparent().remove(p._p)
 for p in d.paragraphs:
  if p._p.xpath('.//a:blip'):p.paragraph_format.keep_with_next=True
 d.save(M/(name+'_final.docx'))
d=Document(M/'Manuscript_v5.docx');P=d.paragraphs
blocks(11,13,"""Pathological complete response (pCR) after neoadjuvant chemotherapy provides prognostic information in breast cancer. Its association with subsequent survival varies by tumour subtype [1]. At the time of the diagnostic biopsy, however, the surgical outcome is still months away. An estimate of the probability of pCR could help clinicians discuss the likely response to a planned regimen with a patient. The evidence needed for that discussion differs from the evidence needed to choose between treatments. A model fitted to patients who received chemotherapy can describe response under the regimens observed. It cannot establish whether an individual patient would benefit more from another regimen.

Pretreatment biopsies contain malignant cells, stromal cells and infiltrating leukocytes. Bulk RNA measurements reflect both the proportions of these cells and transcriptional activity within them. Deconvolution uses reference expression profiles to estimate the contribution of different cell populations [2]. An alternative approach ranks selected transcripts within each biopsy to summarize the expression of a gene set. Both approaches have been used to describe macrophage activity. The designation M1-like is especially difficult to interpret in bulk tissue because an interferon response can involve macrophages, other antigen-presenting cells and neighbouring tumour cells. A high score may therefore identify an inflamed tumour even when the abundance of macrophages is unknown.

The choice of reference model determines what an apparent improvement in prediction means. A study that compares a macrophage signature only with age and receptor status leaves much of the variation in tumour biology unaccounted for. The signature can then receive credit for information about grade, proliferation or immune infiltration that might already be available from the same biopsy. Adjustment for clinical predictors addresses whether the score has an independent association with response under that model. It does not establish how often the score changes the ranking of patients or improves the accuracy of their predicted probabilities. Comparing several reference models on the same records helps distinguish these possibilities.

We evaluated two M1-like features in pretreatment breast cancer cohorts. We first examined whether the association with pCR persisted after removing repeated microarrays and accounting for receptor status. We then asked how much discrimination the rank score added as the reference model incorporated proliferation and immune transcription. Following the distinction between model development and validation in TRIPOD, we applied a fully specified model to a separate RNA sequencing series without using its outcomes to set the prediction scale. This allowed us to examine both discrimination and calibration across assays. Finally, we used digital counts of tumour-infiltrating lymphocytes (TILs) on haematoxylin and eosin sections to ask whether an expression score contributed information beyond an immune measurement obtained by a different method.""")
put(P[16],P[16].text.replace('Table 1 gives study roles and missingness.','Tables 1A and 1B describe the study populations, available covariates and specimen sources.'))
put(P[21],P[21].text+' Supplementary Table S2H gives the frozen prediction equations and development-set scaling parameters.')
put(P[22],P[22].text.replace('[21]','[15]'))
put(P[23],P[23].text.replace('[15]','[16]').replace('[16]. We used','[17]. We used').replace('[17,18]','[18,19]').replace('[19,20,22]','[20–22]'))
put(P[27],P[27].text.replace('(Figure 3)','(Figure 3 and Supplementary Tables S2A–S2C)'))
put(P[28],P[28].text.replace('Table S2 and','Supplementary Tables S2D–S2F and'))
put(P[30],P[30].text+' Supplementary Table S2G reports calibration intercepts and slopes with 95% confidence intervals for all four reference models and their M19 extensions.')
nb=pd.read_csv(R/'gse163882_recalib_dca.csv')
def gains(mode):
 x=nb[(nb['mode']==mode)&(nb.threshold==.3)].set_index('ref').gain
 return ', '.join(('0.000' if x[k]==0 else f'{x[k]:+.3f}'.replace('-','−')) for k in ('C','CI','CIP')).replace(', −0.014',' and −0.014').replace(', −0.002',' and −0.002')
put(P[31],P[31].text.split(' At a 30%')[0]+f' At a 30% pCR threshold, the net benefit differences for C, CI and CIP, respectively, were {gains("locked")} with frozen predictions and {gains("updated")} after updating the intercept (Figure 4). Differences compare each M19 extension with its corresponding reference under the same calibration policy. The threshold illustrates a hypothetical decision.')
P[32].insert_paragraph_before('Relative to the clinical reference, ΔAUC was 0.025 (95% CI 0.008–0.043) when M16 replaced M19, 0.003 (0.001–0.005) when histological grade was included in both models on matched records, and 0.034 (0.013–0.056) after excluding records with unknown stage (Supplementary Table S2G).')
s=pd.read_csv(R/'Table_S3_subtype_stratification.csv')
def val(src,sub):
 r=s[(s.source==src)&(s.ref=='C')&(s.subtype==sub)].iloc[0]
 return f'{r.delta_auc:+.3f} ({r.delta_auc_lo:.3f} to {r.delta_auc_hi:.3f})'.replace('-','−')
put(P[32],P[32].text+f' In the principal series, the clinical-reference ΔAUC was {val("Principal","HR+/HER2-")} in HR-positive, HER2-negative disease and {val("Principal","TNBC")} in triple-negative breast cancer (TNBC). The corresponding external estimates were {val("External","HR+/HER2-")} and {val("External","TNBC")}. Across both settings, the six subtype-specific point estimates after inclusion of immune activity ranged from −0.008 to −0.002.')
blocks(38,43,"""The apparent contribution of the M1-like score depended on what the reference model already knew about the tumour. Against age and receptor status, the rank score improved discrimination when transported from microarray data to an independent RNA sequencing series. Most of that improvement disappeared when the reference included immune transcription. Proliferation alone also reduced the gain, although the attenuation was less pronounced. These comparisons used the same external records and outcomes. Differences in the composition of the evaluation sample therefore cannot explain the contrast between the clinical and molecular benchmarks.

The association analysis helps explain why a marker can appear promising in a retrospective series yet contribute little to a prediction model. The receptor-adjusted NNLS estimates pointed in the same direction across the principal cohorts. With only three independent series, the modified Hartung–Knapp interval allowed for considerable uncertainty about the average effect. The rank score also retained an association after adjustment for proliferation alone. Once the reference included immune activity, the association weakened and the paired predictions changed little. The clinical relevance of a marker depends in part on which measurements would be available when a clinician requests the test.

Histological grade deserves particular attention because it is often available from the diagnostic biopsy without another molecular assay. Grade captures features of differentiation and mitotic activity that age and receptor status leave unresolved. The attenuation after accounting for grade makes the clinical-only comparison a poor estimate of what a laboratory might gain by adding the score to routine pathological assessment. The grade analysis also restricted the development and evaluation sets to records with interpretable grades. Differences in case selection and grading practice may contribute to the attenuation. A study with central grading and consistently recorded tumour and nodal stage would provide a stronger clinical benchmark.

The subtype analysis illustrates the difficulty of transporting an interaction across populations. In the principal series, evidence for an interaction between subtype and M19 was strong with the clinical reference (P = 0.0004). Discrimination improved in HR-positive, HER2-negative disease, whereas the point estimate in TNBC was slightly negative and its interval included zero. In the external series, the improvement in HR-positive, HER2-negative disease persisted, but TNBC also showed a gain. The external interaction test provided little evidence of heterogeneity. Differences in treatment, patient selection and receptor ascertainment could influence these comparisons. In particular, the development series used an expression proxy for HER2, which may assign some tumours to different strata than clinical testing would. The more consistent observation was that no subtype, including HER2-positive disease, showed an appreciable gain in either setting once the reference included the immune score. These exploratory findings give little support for restricting an M1 assay to one subtype.

The overlap between the two expression panels offers a direct explanation for part of their correlation. CXCL9 and IDO1 are components of an interferon-γ–related transcriptional response [23], and CD80 is expressed by activated antigen-presenting cells. Retaining the same transcripts in both scores can couple their values even in the absence of broader biological coordination. Removing all three shared genes left a strong correlation. Recruitment of lymphocytes, local interferon signalling and activation of neighbouring myeloid cells could give rise to coordinated expression across the remaining genes. The data cannot determine the order of these events or distinguish recruitment from activation within a cell population.

The single-cell observations further qualify the macrophage interpretation. Although macrophages had the highest average module expression, the signal in other myeloid cells was comparable to that in lipid-associated macrophages. The genes with the highest expression in a given compartment also differed. Bulk expression can increase when the fraction of a cell type rises, when cells express more of a transcript, or when both occur together. The atlas and the response cohorts comprise different specimens. Without matched measurements, we cannot estimate the contribution of each compartment to a given patient’s score or attribute a response association to a specific macrophage state.

Digital histology provided a complementary test of the immune explanation. A density measurement describes the number of lymphocytes per unit of analysed tissue, whereas a transcriptional score may also reflect their activation and interactions with other cells. The two measurements need not rank biopsies in the same order. The association of M19 with pCR after adjustment for TIL density is compatible with that distinction. The interval for the change in cross-validated AUC, however, spanned both a loss and a potentially useful gain. Repeating the folds reduces dependence on a particular split but cannot compensate for a small number of independent outcomes. The digital density measure also differs from a pathologist’s estimate of stromal TIL percentage, so these results should not be extrapolated to visual scoring.

Transport across assays exposed a separate issue with absolute risk. The frozen models tended to underestimate the frequency of pCR even when their calibration slopes were close to one. Within-sample ranks can preserve relative expression across platforms while differences in baseline response remain. Updating the intercept moves patients across a probability threshold without changing their rank. This explains why the comparison of net benefit could change after updating even though the AUC was unchanged. The updated models used the same outcomes for estimating the shift and assessing performance. Their Brier scores describe the fit achievable in this sample and may be optimistic for future patients.

A decision curve also requires a clearly defined action. Here the positive outcome was pCR and the hypothetical action was triggered by a high predicted probability. A clinician considering treatment intensification for likely residual disease would face a different decision, with different consequences for false positives and false negatives. The observed threshold comparisons do not establish that changing therapy according to the M1 score improves outcomes. The survival analyses in TCGA address another question because prognosis after diagnosis reflects the subsequent course of disease and treatment as well as initial response.

Several limitations affect the precision and generalizability of these estimates. The audit could identify shared arrays but could not reliably link separate biopsies from the same patient. Repeated title suffixes in the external series warrant clarification with the depositors. Source studies differed in response definitions, specimen handling and availability of clinical variables. The trial analyses used narrower covariate sets and the I-SPY2 assay lacked a signature gene. The external bootstrap quantified variation in the evaluation records conditional on a single development fit. It did not capture uncertainty from selecting a different development cohort. Finally, the subtype comparisons were exploratory and used no multiplicity correction. An independent evaluation should specify the intended clinical decision, available pathology measurements and calibration policy before examining outcomes.""")
put(P[46],P[46].text.replace('Table 1','Tables 1A and 1B'))
refs=[p.text for p in P[54:77]]
for old,before,after in [(3,'Hatzis C.','Hatzis C, Pusztai L, Valero V, et al.'),(3,'305:1873.','305:1873–1881.'),(4,'12. doi','12:R5. doi'),(10,'7:603.','7:603–608.'),(13,'11. doi','11:6175. doi'),(14,'15. doi','15:99. doi'),(17,'g7594-g7594','g7594')]:
 assert before in refs[old-1];refs[old-1]=refs[old-1].replace(before,after)
refs.insert(14,refs.pop(20))
for i,r in enumerate(refs,1):
 p=P[53+i];put(p,re.sub(r'^\[\d+\]',f'[{i}]',r));p.paragraph_format.keep_together=True
put(P[78],'Table 1A. Baseline characteristics')
p=P[81].insert_paragraph_before('Table 1B. Platforms and specimen sources',style='Heading 2')
d.tables[1]._tbl.addprevious(p._p)
page(P[82]);put(P[84],P[84].text+' Supplementary Table S2G reports calibration intercepts and slopes with 95% confidence intervals for all four frozen model pairs.')
put(P[100],'A and B show observed fractions in equal-frequency groups. C and D show net benefit. Dashed lines denote the reference and solid lines its M19 extension throughout. The updated curves reuse the evaluation outcomes. '+P[100].text.split('C denotes')[0][:0]+'C denotes age, ER and HER2. CI adds immune activity and CIP adds both immune activity and proliferation.')
embed(d,3,'4')
print('body',sum(len(x.text.split()) for x in d.paragraphs[d.paragraphs.index(P[10]) if False else 10:next(i for i,p in enumerate(d.paragraphs) if p.text.startswith('6  Dec'))] if x.style.name=='Normal'))
save(d,'Manuscript_v5')
d=Document(M/'Supplementary_Material.docx');P=d.paragraphs
for j,i in enumerate([39,42,46,49,53,56,60,69]):
 put(P[i],re.sub('^Table S2( continued)?\\.',f'Table S2{chr(65+j)}.',P[i].text).replace('ISPY','I-SPY2').replace('HER2-','HER2−'))
put(P[60],'Table S2G. Frozen model performance and sensitivity analyses')
put(P[69],'Table S2H. Frozen prediction equations')
put(P[95],'Heat maps show pairwise Spearman correlations. Each bar shows VIF* for one M1 feature modelled with immune activity, proliferation and, where available, log-transformed TIL density. Joint VIFs are reported separately in Table S4.')
put(P[99],P[99].text.replace('Table S2 gives','Tables S2D–S2F give'))
for row in d.tables[14].rows:
 for cell in row.cells:
  if cell.text=='til':put(cell.paragraphs[0],'TIL')
embed(d,0,'S1')
save(d,'Supplementary_Material')
d=Document(M/'TRIPOD_Checklist.docx')
put(d.paragraphs[1],'Development and external evaluation of incremental models. Numbered sections refer to the final manuscript. M1–M4 identify Supplementary Methods. Open items require source verification or author input.')
locs="""Title and subtitle
Abstract
§1, paragraphs 1–3
§1, paragraph 4
§§2.1–2.3, Tables 1A–1B
§2.1, M1
§2.1, Tables 1A–1B
§2.1, M1, M3, Table S1
§§2.1–2.2, M3, Tables S2D–S2F
§2.1, M1
§2.1
§§2.1–2.2, M1–M2, Table S0
§§2.1–2.2
§2.1, Tables 1A and S1
§§2.1, 3.2, M1, M3, Table S2G
§2.2, M2–M3, Table S2H
§§2.2–2.3, M3
§2.3, M3, Table S2H
§2.3, M3, Tables 2 and S2G
§§2.3, 3.2, M3
§§2.1–2.3, Tables 1A–1B, M1–M2
§3.1, Figure 1, Table S1, M1
§§2.1, 3.1, Tables 1A–1B and S1
§§2.1, 3.2, 4, Tables 1A–1B
§§3.1–3.3, Tables 1A, 2, S1, S2A–S2G and S3
§2.2, M2, Table S0
§2.3, M3, Table S2H
§2.3, M3, Table S2H
§§3.1–3.3, Table 2, Tables S2A–S2G, Figures 2–5
§3.2, Figure 4B and 4D, M3
§4, final paragraph
§§3.2, 4, Figure 4
§§4–5
§§4–5
§6, M1–M4, Table S2H
§6, funding and sponsor role""".splitlines()
rows=d.tables[0].rows[1:];assert len(locs)==len(rows)
for row,loc in zip(rows,locs):
 put(row.cells[2].paragraphs[0],loc)
 if row.cells[0].text=='4b':put(row.cells[3].paragraphs[0],'Open. Recruitment windows and assessment dates are unavailable in the manuscript.')
 if row.cells[0].text=='17':put(row.cells[3].paragraphs[0],'Apparent Brier scores and net benefit after intercept updating. No independent validation of the update.')
 if row.cells[0].text=='14b':put(row.cells[3].paragraphs[0],'No univariable screening. Panels fixed before fitting. Univariable pCR estimates are not reported.')
save(d,'TRIPOD_Checklist')
backup=Path('logs/HUMAN_TODO_pre_final.md')
if not backup.exists():shutil.copy2(M/'HUMAN_TODO.md',backup)
(M/'HUMAN_TODO.md').write_text("""# Final author review

Use Manuscript_v5_final.docx, Supplementary_Material_final.docx and TRIPOD_Checklist_final.docx together. Use Figure_4_final and Figure_S1_final for separate uploads. Other figures are unchanged.

## Author information and declarations

- [ ] [HUMAN_FILL: confirm authorship, order, affiliations, ORCID, email, postal address and consent to submit.] Title page.
- [ ] [HUMAN_FILL: confirm institutional ethics determination, consent basis, permission for publication and data-use conditions.] Section 6. Check LM22 terms before distributing any matrix.
- [ ] [HUMAN_FILL: confirm funding, sponsor role, conflicts, contributions, acknowledgements and AI-use disclosure.] Section 6, TRIPOD item 22.
- [ ] [HUMAN_FILL: provide the persistent repository URL, version, release date and access conditions.] Section 6, TRIPOD item 21. Retain the full-precision coefficients alongside Table S2H.

## Source checks before submission

- [ ] Sections 2.1–2.2, Tables 1A–1B and Supplementary Methods M1–M3. Confirm recruitment dates, centres, treatment schedules, preservation, source pCR definitions and blinding where recoverable. Flag unavailable details explicitly. Check TRIPOD items 4b, 5a, 5c, 6b, 7b and 12.
- [ ] Sections 2.1 and 3.2, Table S1 and Table S2G. Clarify repeated GSE163882 title suffixes with depositors if possible. Check the relationship of the Chen classifier paper to the GEO record, which links a different publication.
- [ ] Sections 2.2–2.3 and M1–M3. Confirm the ERBB2 proxy, immune panel coverage, TIL response coding and trial adaptations against source documentation. Trial estimates are in Tables S2D–S2F.
- [ ] Sections 3.2 and 4. Confirm that the hypothetical threshold is appropriate for the narrative. Intercept-updated estimates reuse evaluation outcomes. Check Figure 4 and the four calibration pairs in Table S2G.

## Production

- [ ] Check journal requirements for references, figure dimensions, word count and declarations. Confirm the order of citations after any further edits. Decision curve analysis is reference 15 and TRIPOD is reference 18.
- [ ] Check the final Word proof and the journal-generated PDF. Verify Tables 1A–1B, S2A–S2H and S4, Figure 4 line types and the single-feature VIF* panel in Figure S1. Obtain approval from every author before submission.
""",encoding='utf8')
