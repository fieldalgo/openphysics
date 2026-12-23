# 매개변수 맞춤

[English](../../../../../packages/simcase/fit.md) | **한국어**

[simcase 개요](overview.md)

`simcase.fit`은 모델 문서의 값을 측정 데이터에 가중 최소제곱으로 맞추고, 데이터가 그 값을 얼마나 잘
정하는지 알려 줍니다. 매개변수는 범위가 있는, 문서의 물리 값이나 재료 값입니다. 데이터 행은 실행
`summary.json`의 값과 그 측정값입니다. 실행 하나는 보통 문서의 보통 실행입니다. 각 매개변수의 잎을
바꾼 [스윕 점](sweep_point.md)이고, [`optimize`](optimization.md)가 점을 실행하듯 실행합니다. 문서
형식은 바뀌지 않고, 맞춤은 별도의 spec이 적습니다.

```python
from simcase import fit

result = fit({
    "model": "slab.json",
    "parameters": [
        {"name": "k", "path": "materials.wall.thermal_conductivity",
         "lower": "0.5 W/(m K)", "upper": "10 W/(m K)", "start": "1 W/(m K)"},
        {"name": "q", "path": "physics.heat.inward_heat_flux.right",
         "lower": "0 W/m^2", "upper": "1e5 W/m^2", "start": "5e4 W/m^2"}],
    "data": [{"name": "T1", "result": "derived.T[0]", "value": 312.31, "unit": "K", "sigma": 0.05},
             {"name": "T2", "result": "derived.T[1]", "value": 330.95, "unit": "K", "sigma": 0.05}],
})
result.status                        # "converged"
result.parameters[0]["value"]        # k, W/(m K) 단위
result.parameters[0]["interval"]     # 95 % 구간
result.jacobian["step"]              # 쓴 유한차분 보폭
print(result.report())
result.save("out")                   # fit.json과, 맞춘 문서 model.json
```

모델은 Python 호출 가능 객체일 수도 있습니다(`fit(spec, model=f)`). `f({이름: SI float})`는
`{결과: 수 또는 목록}`을 돌려주고, 매개변수의 범위는 SI의 수이며 행에는 단위가 없습니다.

## spec

| 키 | 값 |
|---|---|
| `model` | 모델 문서. 경로(spec이 파일이면 spec 파일 기준), 또는 Python에서 `fit(spec, model=...)`로 넘긴 문서 dict, `Document`, 호출 가능 객체 |
| `parameters` | `{"name", "path", "lower", "upper", "start"}`의 목록 |
| `data` | 행 `{"name", "result", "value", "unit", "sigma"}`의 목록, 또는 `{"csv": 경로, "result": 목록 경로}` |
| `level` | 구간의 수준(기본 0.95) |
| `absolute_sigma` | `true`(모든 행에 `sigma`가 있을 때의 기본): 공분산이 σ를 주어진 대로 씀. `false`: 잔차로 추정한 s²로 크기를 맞춤 |
| `jacobian` | 선택: `{"scheme": "forward" 또는 "central", "output_noise": ε, "step": h}`. [보폭](#유한차분-보폭) 참고 |
| `starts` | 선택: `{"count": k, "seed": s}`, [`optimize`가 뽑듯](optimization.md#다중-시작) k번의 탐색 |
| `max_evaluations` | 시작마다 최대 실행 수(매개변수 n개에 기본 100 (n + 1)) |
| `tolerance` | `least_squares`의 `ftol`, `xtol`, `gtol`(기본 1e-8) |
| `max_nodes` | 영역 모델의 실행마다 메시 노드 한도(기본 50,000; 없으면 `null`) |

- **매개변수의 `path`**는 [`sweep_point`](sweep_point.md)가 받는 물리 값이나 재료 값입니다. 물리 항목의
  물리량 하나(`physics.heat.inward_heat_flux.right`)나 로컬 재료 레코드의 스칼라 물성
  (`materials.wall.thermal_conductivity`)입니다. 스윕이 거부하는 중첩 잎
  (`physics.heat.convection.top.heat_transfer_coefficient`)은 스윕의 말로 거부합니다.
- **형상 매개변수는 거부합니다**(`parameters[i].path`에서 `FitError`, 코드 `E-CONTRACT`). 형상 값을
  바꾸면 모델을 다시 메시하므로 이웃한 값 사이에서 잔차가 튀고, 유한차분 야코비안이 의미가 없습니다.
- **범위와 `start`**는 잎의 물리량의 한 단위로 쓴 물리량 텍스트이고, `optimize`와 같습니다. `start`의
  기본은 문서의 값(호출 가능 객체는 범위의 가운데)입니다. 실행마다 각 매개변수를, 리더가 정확한 값으로
  되읽는 범위 단위의 가장 짧은 텍스트로 씁니다.
- **행의 `result`**는 `summary.json`의 스칼라 하나 `{"value", "unit"}`(또는 맨 수)에 이르는 점 경로,
  또는 목록의 항목 하나 `path[i]`, `path[i][j]`입니다. 목록은 목록으로도, 문서의 `results.derived`
  탐침처럼 `{"value": [...], "unit"}`으로도 쓸 수 있습니다(`derived.T[2]`).
- **행의 `value`**는 `unit` 단위의 수이고, 표준편차 `sigma`는 같은 단위의 수입니다(차이: 0.05 degC는
  0.05 K). `unit`이 없으면 값은 결과가 기록된 단위입니다. `sigma`는 모든 행에 주거나 어느 행에도 주지
  마십시오. 없으면 모든 행의 가중치가 1이고 잡음의 크기를 추정합니다.
- **CSV 파일**은 열 `name,value,unit,sigma`(없으면 빈 `sigma`)와, `result` 열 또는 spec의 `data.result`를
  가집니다. `data.result`는 행들이 차례로 그 항목인 목록 경로입니다. 파일은 UTF-8 텍스트여야 하고(앞의
  바이트 순서 표시는 받습니다), 다른 인코딩은 `data.csv`에서 `FitError`로 거부합니다.

## 맞추는 방법

- **잔차와 비용.** SI로 r_i = (y_model,i − y_i) / σ_i입니다. σ가 없으면 탐색은 모든 잔차를 데이터의 SI 값의
  √(평균 y_i²)인 데이터 척도 하나로 나눕니다. 그래서 작은 출력(m 단위 변위)의 맞춤이 절대 허용오차에 멈추지
  않습니다. 공분산은 그 척도에 따라 바뀌지 않고, 잔차·비용·s²·s는 데이터의 단위로 보고합니다. 비용은
  ½ Σ r_i²입니다.
- **탐색.** `scipy.optimize.least_squares`(trust-region reflective)를 범위와 함께, 범위 사이에서 [0, 1]로
  SI에서 정확히 축척한 매개변수에 씁니다. 그래서 GPa로 쓴 모델과 Pa로 쓴 같은 모델은 똑같이 맞춰집니다.
  `x_scale`은 1입니다.
- **한 점은 한 번만 실행합니다.** 맞춤은 실행한 점을 모두 기억합니다.
- **여러 시작.** 시작 0은 매개변수의 `start`이고, 나머지는 seed에서 뽑은 스크램블 라틴 하이퍼큐브의
  점입니다. 시작마다 자기 예산을 가진 온전한 탐색입니다. 비용이 가장 낮은 것이 이기고(같으면 낮은
  시작), `starts`가 모든 시작의 점, 상태, 비용, 실행 수를 나열합니다.

### 유한차분 보폭

솔버 허용오차 때문에 실행 출력에는 잡음이 있고, 그 잡음보다 훨씬 작은 보폭은 모델이 아니라 잡음을
차분합니다. 그래서 보폭은 밝혀 둔 상대 출력 잡음 수준 ε에서 정합니다.

- **ε, 출력 잡음:** 주어지면 `jacobian.output_noise`. 아니면 문서는 물리 항목들의 `relative_tolerance`
  중 가장 큰 값입니다. 문서에 쓴 값, 없으면 그 kind의 slot 표 기본값(기본값을 밝히지 않은 slot은
  1e-6)입니다. 그런 허용오차가 없는 kind의 문서(고정 메시의 직접 풀이)는 1e-12입니다. 호출 가능 객체의
  ε는 기계 엡실론 2.22e-16입니다.
- **보폭 h**는 축척한 좌표(각 매개변수 범위의 비율)에서 전진 h = √ε, 중심 h = ε^(1/3)이고, [√eps, 0.1]
  또는 [eps^(1/3), 0.1]로 자릅니다. 호출 가능 객체의 기본값에서는 축척한 상자 위 SciPy의 `2-point`,
  `3-point` 기본 보폭과 같습니다. `jacobian.step`은 h를 직접 정합니다.
- **범위 끝에서는** SciPy의 유한차분 규칙을 따릅니다. 상자를 벗어날 전진 보폭은 방향을 돌리고, 들어가지
  않는 중심 차분은 한쪽 차분이 됩니다.
- **보폭을 보고합니다.** `result.jacobian`에 방식, 보폭, ε와 ε의 출처가 있고, `report()`가 그 줄을
  출력합니다.
- **야코비안 하나의 실행은 함께** 작업자 풀에 갑니다. 그래서 매개변수 n개, 작업자 w개의 맞춤은
  야코비안마다 실행 약 ⌈(n + 1)/w⌉번의 벽시계 시간이 듭니다.

상대 허용오차 1e-6까지 반복한 풀이에서 1e-8 보폭은 반복의 잡음을 차분합니다. [검증](#검증)의 F9를
보십시오. 그런 모델은 잡음을 밝히거나 솔버의 허용오차를 낮추십시오.

## 최적점의 불확도

J를 최적점에서 SI 매개변수에 대한 r의 야코비안, 행 m개, 매개변수 n개라 하면:

- **σ가 주어지면**(`absolute_sigma`) C = (JᵀJ)⁻¹이고, 구간은 θ ± z √C_ii, z는 정규분위수(95 %에서
  1.960)입니다.
- **σ가 없으면** s² = 2 비용 / (m − n), C = s² (JᵀJ)⁻¹이고, 구간은 자유도 m − n의 Student t 분위수를
  씁니다(자유도 3, 95 %에서 3.182).
- **상관:** ρ_ij = C_ij / √(C_ii C_jj).
- **데이터가 정하지 못하는 것.** 맞춤은 열마다 길이를 1로 맞춘 J로 판단합니다. 그 특잇값은 범위, 단위,
  매개변수의 크기에 따라 바뀌지 않습니다. 특잇값을 보고하고, `identifiability`에 가장 작은 비
  s_min / s_max와 판단에 쓴 문턱이 있습니다.
  - **문턱**은 τ = max(1e-6, ε / h)이고, ε는 출력 잡음, h는 보폭입니다. 상대 잡음 ε인 출력의 전진
    차분은 열마다 약 ε / h의 오차를 지니므로, 고정된 문턱이면 그 잡음이 방향을 가릴 수 있습니다. 호출
    가능 객체의 기본값에서는 τ = 1e-6, 1e-6까지 반복한 풀이(h = 1e-3)에서는 τ = 1e-3입니다. 1보다 큰
    인자는 잘 정해진 쌍을 보류합니다. ε = 1e-4에서 비 0.085인 지수 모델은 τ = 1e-2로 구간을 지킵니다(F15).
  - 특잇값이 가장 큰 것의 τ배 미만인 방향은 정해지지 않은 것으로 보고합니다. 매개변수의 조합(단위 열과
    SI)으로 줍니다. 그 방향에서 무게가 1e-3을 넘는 매개변수에는 `not determined` 표시가 붙고 표준오차와
    구간이 없습니다. 데이터가 전혀 보지 못하는 매개변수(길이 0인 열)는 혼자 정해지지 않습니다.
  - 구간이 범위보다 넓은 매개변수에는 `not determined within the bounds` 표시가 붙습니다.
  - |ρ| > 0.99인 쌍은 강하게 상관된 것으로 보고합니다.
  - 이 표시들은 최적점을 바꾸지 않습니다.
- **범위 끝에 있는 매개변수**는 범위 끝이 활성인 것(정해진 매개변수를 모두 자유로 둔 추정에서의
  가우스–뉴턴 보폭이 그것을 범위 끝 너머로 데려감), 또는 범위 끝까지의 거리가 자기 크기에 대한 유한차분
  보폭 h · max(|θ|, |범위 끝|)보다 작은 것입니다. `at the lower bound` 또는 `at the upper bound` 표시가
  붙고, 선형화한 공분산은 내부 최적점에서만 성립하므로 표준오차와 구간이 없습니다. 범위가 얼마나 넓은지는
  상관없습니다.
- **범위 끝을 넘어가는 구간**(매개변수는 범위 끝에 있지 않음)은 전체 공분산을 지키고, 그 항목에
  `interval reaches the lower bound`(또는 `upper`) 표시가 붙으며 `interval_reaches`가 그 쪽을 나열합니다.
- **조건부 구간.** 다른 매개변수의 공분산은 그들 자신의 열에서 구하고, 정해지지 않았거나 범위 끝에 있는
  매개변수는 맞춘 값에 고정하며, s²의 자유도는 m − n_free입니다. 그들의 항목마다 그렇다고 적습니다.
  `conditional_on`이 그 매개변수를 나열하고 표시는 `conditional on a, b`입니다. 맨 위의 `conditional_on`도
  그것들을 나열합니다.
- **범위 끝의 추정**은 다른 구간을 근사로 만듭니다. 그 구간은 그 값을 조건으로 하고, 강하게 휜 모델에서는
  수준이 말하는 것보다 덜 자주 참값을 포함합니다([한계](#한계) 참고). 어떤 매개변수가 범위 끝에 있으면
  `report()`가 "with an estimate at a bound the interval is not a 95 % one"(맞춤의 수준으로)을 출력하고,
  결과의 `interval_warning`과, 구간이 있는 매개변수 항목마다의 `interval_warning`이 그 문장을 가집니다(아니면
  `None`).
- **적합도**(`goodness_of_fit`, `as_dict()`에도 있음), dof = m − n_free:
  - σ가 주어지면 `chi_square` = Σ r_i²(2 비용), `reduced_chi_square` = chi_square / dof, `probability`는
    자유도 dof의 카이제곱 생존함수의 chi_square에서의 값(`scipy.stats.chi2.sf`)입니다. 확률이 0.01 미만이면
    보고서에 "the residuals are larger than sigma explains; the intervals assume that the model is right"를
    덧붙입니다.
  - σ가 없으면 `residual_standard_deviation` s = √(Σ r_i² / dof), 곧 구간이 쓰는 s입니다.
- **수렴은 최적점에 있다는 뜻입니다.** 끝에서 가우스–뉴턴 보폭(범위 끝의 매개변수는 고정)을 표준오차와
  비교하고, 어느 매개변수의 표준오차 0.1배보다 크면 상태는 `not_converged`("the search stopped before the
  optimum: …")입니다.
- **수렴하지 않은 맞춤**에는 불확도도 적합도도 없습니다.

## 결과

| 필드 | 뜻 |
|---|---|
| `status` | `converged`; `not_converged`(실행 예산을 다 썼거나, SciPy가 어느 허용오차에도 이르지 않았다고 보고); `run_failed`(실행이 예외를 냄; 맞춤이 거기서 멈춤) |
| `message` | 이유: SciPy의 메시지, 예산, 또는 실패한 실행과 그 오류 |
| `parameters` | 각각: `name`, `path`, `unit`, `value`(`unit` 단위), `value_si`, `text`(문서에 쓴 대로), `standard_error`와 `interval`(`unit` 단위, 그리고 `_si`), `at_bound`, `conditional_on`, `flags` |
| `covariance`, `correlation` | n × n, SI. 표준오차가 없는 매개변수 자리는 `None` |
| `singular_values`, `not_determined`, `strongly_correlated` | 식별 가능성 묶음 |
| `residuals` | 행마다: `name`, `result`, `unit`(SI), `data`, `sigma`, `model`, `residual` |
| `cost`, `sigma`, `dof`, `scale`, `quantile`, `level`, `conditional_on` | 위와 같음(`scale`은 s², σ가 주어지면 `None`) |
| `jacobian` | `scheme`, `step`, `output_noise`, `noise_source`, `rule` |
| `identifiability` | `ratio`(단위 열 야코비안의 s_min / s_max), `threshold`, `output_noise`, `step`, `factor`, `floor` |
| `interval_warning` | 매개변수가 범위 끝에 있으면 위 문장, 아니면 `None`(구간이 있는 각 항목에도) |
| `goodness_of_fit` | `dof`, `chi_square`, `reduced_chi_square`, `probability`(σ 있음) 또는 `residual_standard_deviation`(σ 없음) |
| `starts`, `evaluations`, `history`, `timings` | 모든 시작; 실행 수; 모든 실행(축척한 점, SI 값, 비용, 상태); 초 |

`result.save(out)`는 `fit.json`과, 문서 모델이면 맞춘 문서 `model.json`을 씁니다.

**실패와 거부.** 예외를 내거나 유한하지 않은 결과를 돌려준 실행은 맞춤을 `run_failed`와 그 실행의 말로
끝냅니다. 벌점 값으로 대신하지 않습니다. `FitError`(`DocumentError`)는 spec 안의 경로에서 다음을
거부합니다: 범위 하나가 없는 매개변수, `lower`가 `upper`보다 작지 않음, 범위 밖의 `start`, 두 단위로 쓰거나
다른 물리량인 범위, 형상 경로, 스윕이 거부하는 경로, 한 값을 가리키는 두 매개변수, 반복된 이름, 모르는
키, 일부 행에만 있는 `sigma`, σ ≤ 0, (0, 1) 밖의 `level`, 범위 밖의 보폭이나 잡음 수준, 매개변수보다
적은 행(σ가 없으면 많지 않은 행), 호출 가능 객체에 준 `workers`. 첫 실행에서는 결과가 `summary.json`의
스칼라 하나가 아니거나, 단위가 그 결과의 물리량의 단위가 아닌 행을 거부합니다.

## 작업자 프로세스

`fit(spec, workers=N)`은 문서 모델의 모든 실행을 N개의 작업자 프로세스에서 돌립니다. 작업자는
[`run_points`](sweep_point.md#점-실행-run_pointspoints--workersnone-max_nodes50_000-on_resultnone)의 것과
같습니다. 모든 OS에서 spawn으로 시작하고, 각각 BLAS 스레드 하나이며, 스크립트에는
`if __name__ == "__main__":` 보호가 필요합니다. 야코비안 하나의 점들은 함께 실행됩니다. 결과는 작업자가
끝낸 순서가 아니라 점의 번호로 받으므로, 맞춤은 작업자 수와 상관없이, 그리고 BLAS 스레드 하나의 직렬
실행과 비트 단위로 같습니다(그러려면 `OPENBLAS_NUM_THREADS=1`). 풀 하나가 맞춤 전체를 맡습니다. 호출
가능 객체 모델은 이 프로세스에서 평가하며 작업자를 받지 않습니다.

## 한계

- **선형화한 구간.** 구간은 최적점의 야코비안에서 나옵니다. 강하게 비선형인 모델, 범위 끝이나 그 가까이의
  최적점, 어떤 방향을 잘 정하지 못하는 데이터에서는 오해를 부를 수 있습니다. 프로파일 우도 구간은
  없습니다.
- **사전분포나 정칙화는 없습니다.**
- **데이터는 요약 스칼라와 목록 항목입니다.** 한 점의 탐침은 문서의 `results.derived` 탐침입니다. 시간
  이력은 데이터가 아닙니다.
- 이 버전에는 **형상 매개변수가 없습니다**(다시 메시합니다).
- **출력 잡음**은 `relative_tolerance` slot에서만 읽습니다. 다른 허용오차(`temperature_tolerance` 등)로
  반복을 멈추는 kind는 `jacobian.output_noise`를 밝혀야 합니다.
- **보폭은 각 매개변수 범위의 비율입니다.** 범위가 아주 넓은 매개변수는 절대 보폭이 커서, 비선형
  매개변수라면 차분이 거칩니다. 비선형 매개변수의 범위는 그 값에서 몇 자릿수 안으로 두거나
  `jacobian.step`을 밝히십시오.
- **강하게 휜 모델.** 다섯 점의 y = θ²에서 θ = 0.1, σ = 0.05(400번, 관문 없음)일 때, 맞춤은 31 %의 회차에서
  θ를 아래 범위 끝에 두고 구간을 주지 않았습니다. 준 선형화 구간은 95 %가 아니라 88 %의 회차에서 참값을
  포함했습니다.
- **Studio:** `/fit`의 [매개변수 맞춤 페이지](studio_fit.md)가 `thermal.steady2d` 또는 `mechanics.elasticity2d`
  문서의 맞춤을 실행합니다. 명령줄 명령과 MCP 도구는 아직 없습니다.

## 검증

[`tests/simcase/test_fit.py`](../../../../../../tests/simcase/test_fit.py)(호출 가능 객체)와
[`tests/simcase/test_fit_documents.py`](../../../../../../tests/simcase/test_fit_documents.py)(문서)에서
시험합니다. 관문과 그 문턱은 코드보다 먼저 등록했습니다.

| 관문 | 확인 | 문턱 | 측정 |
|---|---|---|---|
| F1 | y = a exp(−b t), t ∈ [0, 2]의 20점, σ = 0.02, 참값 (1, 2), a ∈ [0, 10], b ∈ [0.5, 4], 시드를 둔 400번: 각 95 % 구간의 포함률, σ를 알 때와 모를 때 | 91.7 %–98.3 % | 앎: a 97.25 %, b 94.75 %; 모름: a 96.0 %, b 94.75 % |
| F1 | 400개 추정의 평균과 참값 | 평균의 표준오차 3배 이내 | −0.30(a), −0.06(b) 표준오차; 어느 회차에도 표시 없음 |
| F1-doc | 판, 왼쪽 300 K, 열원 1e6 W/m³, 오른쪽 유입 열유속; 재료 전도도(2 W/(m K))와 열유속(2e4 W/m²)을 0.05 K 잡음의 탐침 다섯에서 | 각 95 % 구간에 참값; 1 % 이내 | k = 1.99744(−0.13 %), q = 19958 W/m²(−0.21 %); 둘 다 안 |
| F2 | y = A θ, A 20 × 3, 행마다 σ: 정규방정식과 (AᵀWA)⁻¹; σ를 모를 때 s² | 상대 1e-9(θ), 1e-6(C) | θ 2.4e-15; C 1.1e-9(σ 앎), 3.0e-9(σ 모름) |
| F3 | y = a b x: (a, −b) 방향 하나가 정해지지 않음 | 비 < 1e-6; 각 ≤ 1e-3 | 비 8.7e-10; 각 0 |
| F3 | y = a b x + 0.1 a x²: 닫힌 형의 ρ와 비교 | 1e-6 | ρ = −0.9999558, 오차 3.5e-12, 표시됨 |
| F3-doc | 두 면 300 K와 열원: 열원과 k를 함께 맞춤 | 정해지지 않음, 또는 ρ가 ±0.99 밖이고 구간이 범위보다 넓음 | 정해지지 않음(비 1.0e-10, τ = 1e-5) |
| F3-doc | 열원을 알고 k만 | 참값이 안; 1 % 이내 | k = 1.99944(−0.03 %), 안 |
| F3-doc | 상대 허용오차 1e-6까지 반복하는 줄 가열 직사각형: 비로만 보이는 기준 전기전도도와 열전도도 | 정해지지 않음, 또는 ρ가 ±0.99 밖이고 구간이 범위보다 넓음 | 정해지지 않음: 비 1.4e-5, τ = 1e-3, 여유 71(허용오차에서 읽은 ε = 1e-6, h = 1e-3) |
| F4 | `least_squares`를 직접 부른 것과(전진, 중심). 최적점이 맞는지가 아니라 연결을 확인합니다 | 상대 θ 1e-8, 비용 1e-12 | θ 1.8e-10 / 1.6e-13, 비용 4.4e-16 |
| F5 | 2에 봉우리, −2에 낮은 봉우리: −2.5에서 시작 하나; 시작 여덟 | 국소 최소와 전역 최소 | p = −1.84와 1.95; 시작 여덟 나열 |
| F6 | 범위 끝의 최적점; GPa와 Pa의 탄성률; 실패한 실행; 거부 | 표시, 구간 없음; 1e-12 | `at the lower bound` 표시, 구간 없음; 다른 하나에 `conditional on a` 표시; 같음; 말과 함께 `run_failed` |
| F7 | 작업자 1과 2를 직렬 실행과(시험 기계에서 최대 둘); 배치마다 거꾸로 돌려주는 대역 풀 | 비트 단위 | 같음, 각 33회 실행; 거꾸로 순서도 같음 |
| F14 | 범위 끝 사례와 한 회차의 F1 모델 | 범위 끝 사례는 보고서와 결과에 구간 경고, F1은 둘 다 없음 | 있음(b의 항목에도; 수준 0.9에서 "90 %"); F1은 없음 |
| F9 | 앞 답에서 시작해 1e-6에서 멈추는 반복으로 푼 F1 모델, 데이터 시드 셋: 1e-8 보폭과 ε = 1e-6의 보폭 | 순진: 오차 ≥ 0.3 또는 보류; 고른 것 ≤ 0.03 | 순진: 시드마다 300회에 수렴 못 함, 보류; 고른 것(h = 1e-3): 2.66e-3, 2.65e-3, 2.68e-3 |
| F10 | m − n = 3, σ 모름: 구간 반폭 / 표준오차 | 3.182 ± 5e-4(NIST/SEMATECH e-Handbook, 1.3.6.7.2) | 3.18245; σ 앎 1.95996(1.960) |
| F11 | 상대 출력 잡음 ε = 0, 1e-8, 1e-6, 1e-4(밝힘)의 y = a b x | 매번 방향 보고, 구간 없음 | 매번 보고: 비 8.7e-10, 3.6e-5, 3.6e-4, 3.7e-3, τ = 1e-6, 1e-4, 1e-3, 1e-2(여유 τ / 비 1146, 2.78, 2.78, 2.74) |
| F15 | t ∈ [1, 2]의 y = a exp(−b t)(단위 열 비 0.085), 출력 잡음 1e-4 | 두 구간 있음; 표준오차가 정확한 모델의 것과 10 % 이내 | 있음; τ = 1e-2; 표준오차 차이 2.8 %, 5.0 % |
| F16 | 범위 끝 가까이의 a ≥ 0(참값 0.02)인 y = a + b x, σ = 0.05, 200번 | b 포함률 92 % 이상; 활성일 때만 범위 끝; 해당할 때 넘어감 표시 | **91.5 %(200 중 183), 등록했으나 미충족**: a가 57회 범위 끝에 있었고 그때 b는 47회 포함(조건부 구간이 좁음); 범위 끝과 표시 규칙은 모든 회차에서 성립(126회 표시) |
| F13 | 열원 없는 판으로 맞춘 F1-doc 데이터; 그리고 F1-doc | 어긋난 맞춤의 보고서는 잔차가 σ로 설명되지 않는다고 말하고, F1-doc은 말하지 않음 | 어긋남: 축소 카이제곱 4.6e4, 확률 0, 문장 있음(열원이 없으면 q/k만 보이므로 k와 q도 정해지지 않음); F1-doc: 축소 카이제곱 0.118, 확률 0.949, 문장 없음 |
| F18 | 막대, 0.2 % 잡음의 mm 단위 최대 변위 20개와 σ 없음, 시작 150 GPa; 그리고 `tolerance` 0.5의 F1 모델 | 수렴, 0.5 % 이내, 참값이 안; 이른 멈춤은 `not_converged` | E = 200.07 GPa(+0.04 %), 구간 [199.91, 200.24], 12회 실행; `not_converged`(고치기 전: 2회 실행 뒤 E = 150 GPa, `converged`) |
| F12 | a의 위 범위를 10, 1e3, 1e6, 1e8로 둔 F1 모델 | 추정, 구간, 표시가 1 % 이내로 일치 | 가장 큰 차이 2.5e-9(추정과 표준오차), 3.7e-10(구간 끝); 어디에도 표시 없음 |

F16에서 b 포함률이 92 %보다 낮은 이유: a가 범위 끝에 있으면 b의 구간은 a = 0을 조건으로 하여 너무 좁습니다. 그런 회차 57번 중 47번을 포함했고, 나머지는 143번 중 136번입니다.

야코비안의 보폭은 두 방식 모두 상자 안과 범위 끝에서 SciPy의 `approx_derivative`와 비트 단위로 같습니다.
시험은 OpenBLAS의 SkylakeX와 Haswell 커널, 스레드 하나에서 돌립니다.
