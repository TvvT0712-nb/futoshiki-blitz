# futoshiki-blitz

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/TvvT0712-nb/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/TvvT0712-nb/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fastest Futoshiki solver for the make.fun bounty
https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

Single self-contained `main.py` (Python 3 standard library only). It reads the
batch from `/input/<id>.in` (or `MAKEFUN_INPUT_DIR`) and writes solved grids to
`/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`); run by hand it also reads stdin
and writes stdout.

Method: bitmask domains with queue-driven propagation (singleton row/column
elimination and inequality bound arc-trimming through empty cells), hidden
singles and naked pairs over dirty rows/columns only, MRV branching with
inequality-degree and conflict-weight tie-breaking, inequality-aware value
ordering, and binary branching. Deterministic, no network, no randomness.

## Run

```sh
python3 -P -s main.py < sample.txt
```
