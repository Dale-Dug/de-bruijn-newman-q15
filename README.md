# An exact positive de Bruijn–Newman constant for an Epstein zeta function

Dale James Raymond · ORCID [0009-0001-1682-8529](https://orcid.org/0009-0001-1682-8529) · Version 1.0.0

The paper identifies the de Bruijn–Newman constant of the principal Epstein zeta function of discriminant −15 with a unique certified double-zero time. In the paper’s normalisation, its strict enclosure is:

```text
0.305270713024307340259337414216 < Lambda_Q15 < 0.305270713024307340259337414217
```

- [Zenodo: canonical citation, paper and evidence](https://doi.org/10.5281/zenodo.24741562)
- [GitHub v1.0.0: exact PDF and full reproducibility ZIP](https://github.com/Dale-Dug/de-bruijn-newman-q15/releases/tag/v1.0.0)

Use the named ZIP under **Assets**, not GitHub’s automatically generated source archive. Extract it, then run `python3 verify_release.py` inside the extracted directory. Expected status: `PASS_PUBLICATION_RELEASE_INTEGRITY_AND_COMPATIBILITY`. See `REPRODUCIBILITY.txt` in the ZIP for the full numerical reconstruction instructions and `LICENSE.txt` for licensing.

This is a computer-assisted preprint with disclosed AI assistance. The release check verifies integrity and certificate compatibility, not the analytic proof. The preprint has not been peer reviewed or formalised in a proof assistant.

## Companion paper: Peaks and switches in the Epstein and Davenport–Heilbronn heat pencils

- [Zenodo v1.4.0: paper, LaTeX source and certificates](https://doi.org/10.5281/zenodo.24962821)
- [Earlier version: Two peaks and a corner in the de Bruijn–Newman threshold for discriminant −15](https://doi.org/10.5281/zenodo.24920525)

The expanded paper studies which nonreal zeros are last to reach the real axis as the mixing weight changes. It treats both the discriminant −15 Epstein pencil and the conductor-five Davenport–Heilbronn pencil. It is a companion to the original fixed-weight Q15 result above, not a replacement for it.

Start with `Reader_Guide.md` on Zenodo. The Complete ZIP contains the SHA-256 manifest, and the individual archive READMEs give the replay instructions.

## Checker source for reviewers

Start with the [paper-to-code map](REVIEW_MAP.md) for line links. The [source tree](source/) contains byte-for-byte copies of selected public checker and consumer code. No certificate arrays, receipts, archives or bundled runtimes are in this tree. Follow the Zenodo release's reproducibility guide for executable checks.

Run `python3 check_source.py` to verify the mirror's [source manifest](SOURCE_MANIFEST.json), or pass the pinned Zenodo ZIP as an argument to compare every file against its archive member. This checks source identity, not the proof or numerical replay.
