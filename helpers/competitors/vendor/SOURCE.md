# Upstream source

The files under `passage_analysis/` and `LICENSE.txt` are unchanged copies
from the public [JWST WFSS line-finding repository](https://github.com/jwstwfss/line-finding)
at commit `e88e95ba7181e6625db2bfb83944e412dca18d14` (2026-03-25).
The upstream authors are Alaina Henry, Marc Rafelski, and Kalina Nedkova.
See `LICENSE.txt` for the MIT license.

Original paths and SHA-256 hashes:

```text
a75bd7951441781a12a1d79af105e6aec1142dde07962f5a795b45ad81e42a21  passage_analysis/find_cwt.py
26e843f0a8be3964c4a0687f8437a4638bc92e0f0b90cff32d785875dedcdff5  passage_analysis/fitting.py
751c6fefd3377f361460f4817fe8bc6c3ee26f0d1cf3736844ff64de63fdb5ec  passage_analysis/mpfit.py
8fac3f8fbe8df940ace3045817bcd0c6a07b8e3e9a396eb13ff02b63f49f9573  passage_analysis/default.config
27ccae73f2aa740c45921d51f9610e57e124b0067b2a307d56ecef360602ee44  LICENSE.txt
```

The adjacent `passage_analysis/__init__.py` is local compatibility code copied
from the already audited adapter. It supplies names expected by the unchanged
upstream wildcard imports and does not alter detection or fitting behavior.
