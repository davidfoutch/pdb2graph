# PDB2Graph v1.0.0 release checklist

Use this checklist to ensure that the GitHub release, installable plugin, and
archived software record describe the same version.

## Before creating the release

- [ ] Confirm the intended release commit and that `git status` is clean.
- [ ] Install `pdb2graph.zip` into a clean supported PyMOL environment.
- [ ] Complete the 1YOK tutorial from installation through CSV export.
- [ ] Confirm the expected 236 nodes and 1,108 edges for the protein-only PSN.
- [ ] Confirm that all four unit tests pass with `python -m pytest -q`.
- [ ] Confirm that `CITATION.cff` reports version `1.0.0` and validates.
- [ ] Confirm that the install ZIP contains no cache files or platform metadata.
- [ ] Confirm that the README and tutorial match the released interface.

## Connect Zenodo before publishing the GitHub release

1. Sign in to Zenodo and connect the GitHub account that controls
   `AgenticGraphAI`.
2. From the Zenodo profile menu, open **GitHub** and click **Sync now**.
3. Enable the `AgenticGraphAI/pdb2graph` repository.

Zenodo must be connected before the GitHub release is published so that it can
ingest the release automatically.

## Publish the release

1. In GitHub, open **Releases** and choose **Draft a new release**.
2. Create tag `v1.0.0` from the verified release commit.
3. Use release title `PDB2Graph v1.0.0`.
4. Attach the verified `pdb2graph.zip` install archive.
5. In the release notes, link the 1YOK tutorial and summarize the supported
   graph, centrality, comparison, ligand, plotting, export, and CASTp features.
6. Publish the release and wait for Zenodo to finish processing it.

## After Zenodo processing

- [ ] Verify the Zenodo record title, creator, version, license, description,
      and files.
- [ ] Record both the version-specific DOI and the concept DOI.
- [ ] Add the version-specific DOI to the manuscript availability statement.
- [ ] Add the software record to the manuscript reference list if required by
      the journal's current data/software citation policy.
- [ ] Add the DOI badge and preferred citation to the README.
- [ ] Rebuild the install ZIP only if repository documentation changed, then
      create a corrective release rather than altering the archived `v1.0.0`.
