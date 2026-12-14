# Contributing to Gene-In Builder

- **Bugs and questions:** open a [GitHub issue](https://github.com/AlexgrothViro/Gene-In-Builder/issues) with `genein-builder --version`, the command, `RESUMO.txt` and the end of the logs in `logs/`. Do not attach patient or unpublished data.
- **Security problems:** see [SECURITY.md](SECURITY.md).
- **Changes:** create a branch, keep one topic per pull request and run `pytest -q` in the `genein-builder` environment (minimap2 2.28 and MEGAHIT 1.2.9). Tests that need those tools are skipped when they are missing. If an output or an option changes, update `README.md`, `docs/manual.md` and `RESUMO.txt` in the same change.
- **Science:** do not change filter or assembly thresholds without a recorded decision, report rates as `x/y (z%)`, and do not present the output as a diagnosis.
- By contributing you agree that your contribution is licensed under the [MIT license](LICENSE). Everyone taking part follows the [Code of Conduct](CODE_OF_CONDUCT.md).

**Português:** relate problemas nas issues com a versão, o comando, o `RESUMO.txt` e o fim dos logs; rode `pytest -q` antes de abrir um pull request e não mude limiares sem decisão registrada.
