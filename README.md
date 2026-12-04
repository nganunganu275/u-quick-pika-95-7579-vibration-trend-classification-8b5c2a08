# Vibration Trend Classification and Onset Estimation

Entry for the make.fun competition
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun).

![competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)
![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nganunganu275/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)
![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nganunganu275/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)

`main.py` (Python 3.13, standard library only) reads a JSON time series from
`/input/<id>.in` and writes `{"label": ..., "onset_time": ...}` to
`/output/<id>.out`. It detects the inactive floor level, removes isolated
glitches and restart transients, smooths the active series with rolling
medians, and classifies the baseline trend (sustained rise, stable step,
spike with recovery, no change, or insufficient data) with a change-point
scan, estimating the onset time where the baseline first departs.
