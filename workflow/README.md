# Scipion workflow

Export the project's workflow from Scipion and save it here as
`openbind-scipionchem-workflow.json`:

* In the Scipion project window: **Project → Export workflow**, or
* from the command line:

```bash
scipion3 python -m pyworkflow.project.scripts.export <project-name> \
    > workflow/openbind-scipionchem-workflow.json
```

The exported JSON records every protocol and parameter in the run — the six
cofolding protocols, the PoseBusters and stereochemistry filters, the
SCORCH rescoring, and the clustering protocol — so it is the authoritative
record of the pipeline. The tables in [`../README.md`](../README.md) and
[`../docs/clustering-parameters.md`](../docs/clustering-parameters.md) are a
readable summary of the same settings.

Once exported, the workflow is re-imported with:

```bash
scipion3 project openbind --import workflow/openbind-scipionchem-workflow.json
```
