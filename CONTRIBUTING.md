# Contributing

Bug reports and reproducibility improvements are welcome through GitHub issues
and pull requests.

Before submitting a change:

```bash
python3 tests/test_core.py
bash tests/check_shell_syntax.sh
```

Please keep public workflow files free of institutional absolute paths, sample
identifiers not already disclosed in the manuscript, access credentials and
large genomic data files. New scientific logic should include a synthetic test
and a short note linking the implementation to the relevant Methods rule.

Changes that intentionally alter a published threshold or classification rule
should be clearly described rather than folded into an unrelated refactor.
