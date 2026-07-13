# Contributing

Issues and pull requests are welcome.

Please keep the numerical fitting code in `fitter.py` independent of GUI
frameworks so it can be reused by the desktop and notebook interfaces.

Before submitting changes:

```bash
python -m py_compile app.py fitter.py
```

For fitting changes, test recovery against a synthetic distribution with known
modal parameters.
