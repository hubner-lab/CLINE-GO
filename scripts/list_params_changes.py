"""Snakemake's `--list-changes params` as it should be: only outputs whose params changed.

Snakemake 9.27.1 (the image's) lists an output of EVERY job whose record holds params,
changed or not: DAG.get_outputs_with_changes() chains the ParamsChange objects that
persistence.params_changed() returns, and ParamsChange.__iter__ yields its files even
when the change is empty (falsy). Its bool() is right, which is why dry-run reasons are
right; but a dry run cannot replace the listing either, because a job already scheduled
by an upstream cascade ("input files updated by another job") never has its params
checked, so its reason never names a params change.

This runs the same Snakemake CLI with ParamsChange.__iter__ yielding files only for a
real change, so the listing holds exactly the outputs whose recorded params differ from
the current rule's. Use it before rerunning anything on a finished results tree. It only
lists; nothing runs. `--list-changes code` and `input` are correct in Snakemake itself.

Run it with the Python of Snakemake's own environment (the image's system python3 has no
snakemake), followed by the usual Snakemake arguments:

    docker run --rm --user $(id -u):$(id -g) -e USER=pipeline -v $PWD:/pipeline \
      cline-go:latest /usr/local/pipx/venvs/snakemake/bin/python \
      /pipeline/scripts/list_params_changes.py -s Snakefile \
      --configfile config_<PROJECT>.yaml --config mode=<MODE> --list-changes params

If a later Snakemake drops or renames ParamsChange, the import below fails loudly
rather than listing nothing.
"""
import sys

import snakemake.persistence as persistence

persistence.ParamsChange.__iter__ = lambda self: iter(self.files) if self else iter(())

from snakemake.cli import main  # noqa: E402  (after the patch on purpose)

sys.exit(main())
