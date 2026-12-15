"""Checks of a prepared sequence set that do not use the pipeline code.

The pipeline validates its own output (:mod:`src.data.checks`, :mod:`src.data.validation`),
but a mistake in a helper they share would pass both. These modules check a set from
scratch, with the rules written out again in plain Python and pandas, so they never import
``src.data`` (``tests/test_verify.py`` fails if one does):

- :mod:`src.verify.rebuild`: every row, excluded site and summary count, rebuilt from the
  source split files;
- :mod:`src.verify.genome`: every window compared with the reference genome, and rbpkit's own
  gene rows compared with it (:func:`~src.verify.genome.check_gene_sequences`);
- :mod:`src.verify.values`: every column of every row holds a sensible value;
- :mod:`src.verify.run`: :func:`~src.verify.run.verify_sequences`, the task ``verify``
  (``conf/verify.yaml``, ``scripts/verify_sequences.py``).
"""
