# Added

## English

- `simcase`: **`simcase.fit` says when a curve's residuals are correlated in row order.** Each curve's `goodness_of_fit.correlation` holds the Durbin–Watson d of its weighted residuals in data order, φ̂ = 1 − d/2, and the probability of so low a d under the fit's own linearized null (exact by Imhof's integral up to 5,000 rows, from the moments of d above). A curve with at least 10 rows, 5 effective degrees of freedom and residuals above the model's output noise is tested; p < 0.01 (Holm's step-down over several curves) flags it with `W-FIT-CORRELATED`. The warning says that either the noise is correlated or the model misses a smooth trend, and that the intervals are too narrow then; every interval is marked in `interval_warning`; the status, estimates and intervals do not change. Only positive correlation is tested, and the report and the Studio fit page say so. `fit(strict=True)` refuses an unacknowledged `W-FIT-CORRELATED` with `E-FIT-STRICT`; the spec's new `accept` list acknowledges it with a reason. [Parameter fitting](docs/packages/simcase/fit.md#residuals-correlated-in-row-order)

## 한국어

- `simcase`: **`simcase.fit`이 곡선의 잔차가 행 순서로 상관되어 있으면 그렇다고 말합니다.** 곡선마다의 `goodness_of_fit.correlation`에 데이터 순서의 가중 잔차에 대한 Durbin–Watson d, φ̂ = 1 − d/2, 맞춤 자신의 선형화한 귀무가설 아래에서 그만큼 작은 d가 나올 확률(5,000행까지는 Imhof 적분으로 정확히, 그보다 많으면 d의 적률로)을 적습니다. 행 10개 이상, 유효 자유도 5 이상, 모델의 출력 잡음보다 큰 잔차를 가진 곡선을 검사하고, p < 0.01(곡선이 여럿이면 Holm의 단계적 절차)이면 `W-FIT-CORRELATED`로 표시합니다. 경고는 잡음이 상관되어 있거나 모델이 매끄러운 추세를 놓치며 그때 구간이 너무 좁다고 말합니다. 모든 구간에 `interval_warning`으로 표시가 붙고, 상태와 추정과 구간은 바뀌지 않습니다. 양의 상관만 검사하며, 보고와 Studio 맞춤 페이지가 그렇다고 말합니다. `fit(strict=True)`는 인정되지 않은 `W-FIT-CORRELATED`를 `E-FIT-STRICT`로 거부하고, spec의 새 `accept` 목록이 이유와 함께 이를 인정합니다. [매개변수 맞춤](packages/simcase/fit.md#행-순서로-상관된-잔차)
