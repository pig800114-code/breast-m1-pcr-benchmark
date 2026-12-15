from diff import *
from docx import Document
from pypdf import PdfReader
from PIL import Image
import sys,shutil,platform,importlib.metadata as md,zipfile
M=Path('manuscript');F=Path('figures');G=Path('for_gemini_review')
for f in M.glob('*.docx'):
 d=Document(f);text='\n'.join(p.text for p in d.paragraphs)
 print(f,len(d.tables),len(d.inline_shapes))
 assert not re.search('BEST1|undeniably|crucial|double-edged sword|pave the way|\ufffd',text,re.I)
 if f.name.startswith(('Manuscript','Supplementary')):assert len(d.inline_shapes)==5
 if f.name.startswith('Manuscript'):assert all(x in text for x in read('citation_verification').doi)
 if f.name.startswith('Supplementary'):assert all('Table S'+str(i) in text for i in range(6))
 with zipfile.ZipFile(f) as z:assert z.testzip() is None
assert len(list(F.glob('*.pdf')))==10
for p in F.glob('*.pdf'):
 assert len(PdfReader(p).pages)==1
 with Image.open(p.with_suffix('.png')) as im:assert min(im.info['dpi'])>299
assert len(read('single_cell'))==133
assert len(read('locked'))==20
assert len(read('gse163882_recalib_dca'))==408
assert read('citation_verification').status.eq('verified').all()
for f in G.iterdir():assert f.read_bytes()==((M if f.suffix=='.docx' else R)/f.name).read_bytes()
print('Verified',len(list(G.iterdir())),'review files')
shutil.copytree('scripts',B/'scripts',dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
shutil.copy2(R/'citation_verification.csv',B/'citation_snapshot.csv')
packages=['numpy','pandas','scipy','statsmodels','matplotlib','pyreadr','python-docx','pillow','pypdf','lxml','patsy']
(B/'requirements.txt').write_text('\n'.join(p+'=='+md.version(p) for p in packages)+'\n',encoding='utf8')
(B/'python_session.txt').write_text(sys.version+'\n'+platform.platform(),encoding='utf8')
(B/'README.md').write_text("""# M1 and breast cancer response

The working project has data, scripts, results, figures, manuscript, logs, for_gemini_review and reproducibility_bundle at its root. Analysis scripts start from GEO matrices and annotations, expression data and atlas counts. Do not import analysis code or cohorts from legacy models.

## Run

Use 64-bit Python and R as documented in python_session.txt and sessionInfo.txt. Put Rscript on PATH. Install Python dependencies with python -m pip install -r reproducibility_bundle/requirements.txt. From the project root run python scripts/run_all.py. For an isolated copy of this bundle, name the folder reproducibility_bundle, create a sibling scripts folder from its scripts copy, and work from their parent. Use a fresh output directory when retaining prior runs. There must be enough disk space for the uncompressed sparse matrix and intermediate files.

The original project already contains the inputs. For a new installation place a lawfully obtained matching LM22.rda in data. Other files are fetched if absent. The historical GPL and GEO inputs in the working project were copied from the local raw archive. sources.csv lists public download locations. Compare with the original input_checksums.csv before replacing a snapshot. HGNC, cBioPortal and GEO files can change. Keep exact archived versions for numerical replication. Reruns overwrite stage outputs. Never load pickle caches from unknown sources.

## Sequence and interpretation

1. 01_fetch_and_audit.py calls fetch.py and audit.py. Series characteristics, array keys, gene medians and linked profiles are created locally.
2. 02_reproduce_v4.py calls scores.py, til.py and 02b_meta_reml.R. stats.py implements grouped CV, Newton updates, percentile intervals and pooling. The random generator is seeded in each new process. diff.py holds legacy values only for comparison. Empty v4 cells mean no numeric result was available in the supplied text. A matching printed value does not establish identity of the underlying fit.
3. 03_v5_upgrades.py runs subgroup, decision, TCGA and single-cell analyses. unpack.py stages the large matrix under logs/wu. single.py streams sparse entries and verifies the total entry count. Use --bulk only for a partial check when the atlas outputs already exist.
4. run_all.py normally uses citation_snapshot.csv. Supply --refresh-doi to query Crossref again. verify.py checks array uniqueness, reconstructs every frozen prediction and checks AUC by pair counting. 04_figures.py produces PDF and PNG. 05_build_docs.py builds the manuscript and review set. package.py checks the outputs and copies scripts into this bundle.

The external analysis unit is a GEO record. A suffix sensitivity is supplied. Grade, known-stage and trimmed-score models are secondary. Updated calibration is apparent. Trial clinical variables are not interchangeable with those in the locked model. I-SPY2 lacks FCGR1A. All model definitions are in the Supplement. The scripts contain no human author declarations. Review HUMAN_TODO.md before release. No data licence or ethics determination is implied by this archive.

## Key outputs

The input hash manifest covers raw data, not the historical draft. Stage manifests describe files at the end of each step. final_checksums.csv describes current output files. Tables S0 and S1 give gene and record provenance. coefficients.csv and predictions.csv are the numerical model audit trail. Table_2_performance.csv contains all calibration intervals. Clinical and biological findings are reported separately. Author sign-off and independent review remain necessary.
""",encoding='utf8')
check('final',list(R.glob('*.csv'))+list(M.iterdir())+list(F.iterdir())+list(G.iterdir())+list(Path('scripts').glob('*.*')))
print('QA passed')
