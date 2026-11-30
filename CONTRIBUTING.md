# Contributing to QIIME2_ITS

Bug reports, questions, documentation fixes and code are all welcome. By taking part you agree to
follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Reporting a problem

Open an [issue](https://github.com/duceppemo/QIIME2_ITS/issues/new/choose). The bug-report form asks
for what makes a report quick to act on:

- the command you ran, and the versions (`qiime2-its --version`, the name of your QIIME2 environment);
- the log of the step that failed: `<output>/logs/<step>.log`. The last line `qiime2-its` prints names
  it;
- `<output>/run_metadata.json`, which records the parameters, inputs and installed QIIME2 plugins.

Check the [Troubleshooting / FAQ](https://github.com/duceppemo/QIIME2_ITS/wiki/Troubleshooting-FAQ)
page first: several common errors are explained there. Security problems go through the
[security policy](SECURITY.md), not a public issue.

## Changing the code

```bash
git clone https://github.com/duceppemo/QIIME2_ITS
cd QIIME2_ITS
pip install -e '.[dev]'
pytest
```

The unit tests mock every external tool, so they run without QIIME2. The
[Development](https://github.com/duceppemo/QIIME2_ITS/wiki/Development) wiki page describes the
project layout.

Before opening a pull request:

- **Add or update tests** for what you changed. A bug fix comes with a test that fails without it.
- **Run `pytest`.** CI runs it on Python 3.9 to 3.13, so avoid syntax newer than 3.9.
- **Run the validation suite** if you changed a command the pipeline sends to QIIME2, ITSxpress,
  `biom` or BBDuk: `validation/run_validation.sh`, inside a QIIME2 environment. The unit tests check
  that the code builds the command it intends to; only a real run shows that QIIME2 accepts it. See
  [Validation suite](https://github.com/duceppemo/QIIME2_ITS/wiki/Validation-Suite).
- **Update the documentation** in the same pull request. The wiki's source is `wiki/*.md` in this
  repository, not the GitHub wiki itself.
- Keep lines to 120 characters, and one topic per pull request.

## Releasing

For maintainers: see "Releasing" on the
[Development](https://github.com/duceppemo/QIIME2_ITS/wiki/Development#releasing) page.
