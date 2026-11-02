# Release checklist

- [x] Historical source code carried over to an integrated repository.
- [x] Three bulk Spearman target outputs reproduced in prior local runs.
- [x] Three 5,000-iteration bootstrap target CIs reproduced in prior local runs.
- [x] Three PyDESeq2 target-level estimates reproduced in prior local runs.
- [x] Raw scRNA target expression matched to all retained existing cell annotations in prior local runs.
- [ ] Execute `scripts/run_all.py` as a single workflow against original project on Mac; attach integrated report.
- [ ] Run `scripts/check_results.py`, `python -m unittest discover -s tests -v` in clean venv.
- [ ] Verify and document upstream cell labels for atlas clusters 4,7,24,39 from source paper.
- [ ] Perform provenance/license/privacy screening of recovered notebooks and archive excerpts.
- [ ] Add checksums and exact retrieval instructions for GEO input data.
- [ ] Build and separately test manuscript figures/tables from reconstructed outputs.
- [ ] Freeze dependency lockfile and record Mac CPU/RAM + Python versions and runtime.
- [ ] Check no secrets, personal paths, private patient data, or large matrices are staged for GitHub.
- [ ] Select license and citation metadata; mint a release DOI only after tests.

## v2 additions — pending manual checks
- [ ] Run integrated analysis and publication generator on the local source matrices; record all reports and hashes.
- [ ] Visually verify each new plot and verify statistics, captions and units against generated tables.
- [ ] Audit complete manuscript DOCX, cross-references, figures, supplementary tables and preprint disclosure.
- [ ] Confirm GSE124395 biliary cluster mappings using independent source annotation evidence.
- [ ] Review every notebook for absolute user paths, private information, pasted tokens and unsupported exploratory statements.
- [ ] Choose a license for original code, establish licenses for external reference materials, and pin reproducible environment requirements.
