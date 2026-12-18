# crack128-b950

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=bounty)

Fastest-Python factorer for up to 128 integers below 2^62. `main.py` strips
small factors with primorial-chunk batch GCDs, screens cofactors with a
Fermat test plus deterministic Miller-Rabin for 64-bit integers, and splits
remaining composites with Pollard-Brent (batched GCD). Standard library only.
