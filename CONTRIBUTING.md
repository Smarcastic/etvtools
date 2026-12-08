# Contributing to etvtools

Bug reports, questions and pull requests are welcome.

- **Bugs and questions:** open an issue at https://github.com/Smarcastic/etvtools/issues. Include the etvtools version (`etvtools --version`), a minimal example, and what you expected to happen.
- **Pull requests:**
  1. Fork the repository and create a branch.
  2. Install with `pip install -e ".[test]"`.
  3. Add or update tests in `tests/`.
  4. Run `pytest`, then open a pull request against `main`.
- **Style:** keep functions small and documented with numpy-style docstrings. Use days for times and O−C values, and years for outer periods. Input arrays should not be modified in place.
- **Scientific changes:** if a change alters fitted values, such as the default error floors, the iteration scheme or the starting grids, say so in the pull request and update `tests/test_regression.py` if needed.

Please be respectful and constructive in all project spaces.
