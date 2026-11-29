[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/c6mnxczqw8-beep/makefun-vibration-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/c6mnxczqw8-beep/makefun-vibration-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification — entry

A program/v1 entry for the make.fun vibration-trend bounty.
`main.py` (Python 3, standard library only) reads each JSON
line in `$MAKEFUN_INPUT_DIR/<id>.in` and writes the series'
label to `$MAKEFUN_OUTPUT_DIR/<id>.out`, following the
contract's vocabulary exactly: only readings with value > 0
are active; `insufficient_data` (too few active readings, too
short an active span, or a clear upward departure only at the
very end) takes precedence; a confirmed change needs 15+
active readings over 14+ days with 6+ before the onset
spanning 10+ days and 7+ after it spanning 14+ days, and the
reported onset is the midpoint of the bracketing interval of
adjacent active readings.

Method: after the precedence rules, three two-segment models
(constant+constant, constant+line, line+constant) are fitted
at every candidate change index with prefix sums and must
clearly beat both a single constant and a single line (a mere
drift is `no_change`); a level step is `step_stable`, a hinge
that keeps rising from the base level is `sustained_rise`
(its onset refined by walking back to where a short moving
average lifts off the base), and a brief dominant excursion
that returns to base is `spike_recovery`. On the kit's eight
public examples the classifier reproduces all eight reference
labels, with onsets at or near the reference brackets (one
step onset exact to four decimals).
