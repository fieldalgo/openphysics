# 불확도와 민감도 분석

[English](../../../../../packages/simcase/uncertainty.md) | **한국어**

[simcase 개요](overview.md)

`simcase.uncertainty`는 모델 문서의 입력 몇 개에 확률분포를 주고 결과를 돌려줍니다. 실행 요약값의
통계와, 각 입력이 그 분산을 얼마나 설명하는지입니다. 통계는 평균, 표준편차, 분위수, 초과확률입니다.
분산의 설명은 1차 Sobol 지수와 전체 Sobol 지수입니다. Morris 선별도 실행할 수 있습니다.

표본 하나는 보통 문서의 보통 실행입니다. 각 입력의 잎을 바꾼 [스윕 점](sweep_point.md)이고, 공개
리더가 읽어 [최적화기](optimization.md)가 점을 실행하듯 실행합니다. 문서 형식은 바뀌지 않고, 분석은
별도의 spec이 적습니다.

```python
from simcase import uncertainty, uncertainty_plan
spec = {"model": "slab.json",
        "inputs": [{"name": "q", "path": "physics.heat1.inward_heat_flux.right",
                    "distribution": {"type": "lognormal", "median": "1e5 W/m^2", "sigma_log": 0.1}},
                   {"name": "k", "path": "materials.steel.thermal_conductivity",
                    "distribution": {"type": "uniform", "lower": "40 W/(m K)", "upper": "60 W/(m K)"}}],
        "outputs": [{"name": "T_max", "result": "maximum_temperature"}],
        "design": {"method": "sobol", "samples": 256, "replicates": 8, "seed": 1},
        "analysis": {"sobol_indices": True, "quantiles": [0.05, 0.5, 0.95],
                     "exceedance": {"T_max": "350 K"}}}
uncertainty_plan(spec)                       # 실행 전에 실행 예산
result = uncertainty(spec, out="uq")         # 실행하며 uq/samples.jsonl, 끝나면 uq/uncertainty.json
result.statistics["T_max"]["mean"]           # {"value": ..., "interval": [lo, hi], "replicates": [...]}
result.sobol_indices["T_max"]["k"]["total"]
```

```sh
python -m simcase uncertainty spec.json --plan             # 예산만
python -m simcase uncertainty spec.json -o uq [--json]     # 예산을 출력한 뒤 실행
python -m simcase uncertainty spec.json -o uq --resume     # 중단된 실행을 이어 감
```

종료 코드:

- 모든 표본이 실행되면 0;
- 실패한 표본이 있으면 3(목록을 출력). `--strict`에서는 모델이나 실행에 인정하지 않은 경고가 있어도
  3([규칙](document_format.md#진단)). 보고서의 `warnings`에 코드별 표본 수가, 경고를 낸 표본에는 그 코드가 있음;
- 거부한 spec이면 2.

## spec

- **`model`.** 문서(spec 기준 상대 경로, dict, `Document`) 또는 `{입력: SI 배열}`을 `{출력: 배열}`로
  바꾸는 Python 호출 가능 객체입니다. 호출 가능 객체는 해석 모델에 씁니다. 평가만 다르고 나머지는 둘이
  같은 코드입니다.
- **`inputs`.** 입력마다 `name`, `path`, `distribution`이 있습니다.
  - 경로는 `sweep_point`가 받는 잎입니다: `geometry.parameters.<name>.value`, 물리 항목의 물리량
    하나, 또는 로컬 재료 레코드의 스칼라 물성(`materials.<m>.<key>`).
  - 라이브러리 재료(`physmat:…`), 표, 모델, 주석이 붙은 값은 이름을 밝혀 거부합니다.
  - 입력은 서로 독립입니다. `correlation`은 거부합니다.
  - 모델의 같은 값을 가리키는 두 입력은 두 이름을 밝혀 거부합니다. 경로는 스윕의 규칙으로 풀므로
    `physics.heat1.prescribed_temperature.left`와 따옴표 표기
    `physics.heat1.prescribed_temperature["left"]`는 같은 값입니다.
- **`outputs`.** 출력마다 `name`과 `result`가 있습니다. `result`는 실행 `summary.json`의 스칼라 하나를
  가리키는 점 경로이고, 최적화기가 읽듯 읽습니다. 호출 가능 객체는 자기 출력에 이름을 붙입니다.
- **`design`.**
  - `method`는 `latin_hypercube` 또는 `sobol`(스크램블; `samples`는 2의 거듭제곱)입니다.
  - `samples`는 반복당 N입니다.
  - `replicates`는 R ≥ 2이고 기본 8입니다.
  - `seed`는 음이 아닌 정수입니다.
- **`analysis`.**
  - `sobol_indices`(참 또는 거짓);
  - `morris`(`{"trajectories": r, "levels": p}`, 유계 입력만);
  - `quantiles`(기본 0.05, 0.5, 0.95);
  - `exceedance`(`{출력: 문턱}`). 문서 출력의 단위는 첫 번째 성공한 실행에서 정해지므로, 다른
    단위로 쓴 문턱은 그때, 나머지 실행 전에 거부합니다.
  - `confidence`(기본 0.95).
- **`failures`.** `report`(기본) 또는 `exclude`. [실패한 표본](#실패한-표본)을 봅니다.
- **`max_runs`.** 기본 20,000. 이보다 큰 계획은 실행 전에 거부합니다.
- **`max_nodes`.** 실행당 절점 한도이고, 최적화기와 같습니다.

| `type` | 매개변수 |
|---|---|
| `normal` | `mean`, `std` |
| `lognormal` | `median`, `sigma_log`(ln X의 표준편차, 수) |
| `uniform` | `lower`, `upper` |
| `triangular` | `lower`, `mode`, `upper` |
| `truncated_normal` | `mean`, `std`, `lower`, `upper`(확률을 1e-6 이상 남겨야 함) |

매개변수 값:

- **단위.** 문서 입력의 매개변수는 모두 한 단위로 쓴 물리량 텍스트입니다. 호출 가능 객체에서는 수입니다.
- **오프셋 단위의 퍼짐.** 오프셋 단위로 쓴 퍼짐(`std`)은 차이입니다. `{"mean": "26.85 degC",
  "std": "2 degC"}`는 300 K와 2 K입니다. degC나 degF의 로그정규 온도는 거부하니 K로 씁니다.

## 표본을 뽑는 방법

- **설계.** 서로 독립인 반복 설계 R개를 뽑습니다. 시드는 `seed`에서
  `numpy.random.SeedSequence(seed).spawn(R)`로 갈라냅니다. 반복 하나는 (0, 1)^d 안의 N점짜리 라틴
  하이퍼큐브이거나 스크램블 Sobol 수열(`scipy.stats.qmc`)입니다.
- **표본 값.** 각 점은 분포의 역누적분포(`ppf`)로 SI 값이 됩니다. 매개변수는 그 전에 SI로 정확히
  바꿉니다. 값은 리더가 같은 SI 부동소수로 다시 읽는, 입력 단위의 가장 짧은 십진 텍스트로 씁니다.
  그래서 mm로 쓴 모델과 m로 쓴 모델은 비트 단위로 같은 표본을 받습니다.
- **Sobol 지수.** 반복 하나가 2d 차원에서 N점을 뽑습니다. 앞의 d열이 행렬 A, 뒤의 d열이 B입니다.
  AB_i는 A의 i열을 B에서 가져온 것입니다. 반복당 N (d + 2)번 실행합니다(Saltelli 2010).
- **Morris.** p수준 격자 위의 궤적 r개, 궤적마다 d + 1번 실행합니다. 걸음은 설계 좌표에서
  Δ = p / (2 (p − 1))입니다.

## 보고하는 것

모든 통계는 반복마다 추정합니다. 보고에는 이것들이 있습니다.

- 반복 추정값의 평균;
- R개 반복에 대한 `confidence` 수준의 Student t 구간;
- 반복 추정값 자체.

반복당 추정:

- **평균.** 표본평균.
- **표준편차.** `ddof = 0`. 층화 표본이나 QMC 표본에서 `ddof = 1`은 분산을 거의 V/N만큼 크게
  잡습니다.
- **분위수.** `numpy.quantile(method="hazen")`. 그리는 위치는 (k − 0.5)/n이고, 층화 표본의 확률이
  같은 칸마다 그 가운데입니다.
- **초과확률 P(Y > t).** t를 넘는 표본의 비율입니다. t를 넘는 표본이 없으면 세 개의 규칙(rule of
  three)에 따른 상한 3/(N R)을 보수적인 수치로 보고합니다. 그 규칙은 독립 표본을 가정하므로, 이
  설계에서는 정확한 한계가 아닙니다.
- **1차 지수 S_i.** mean(y(B) (y(AB_i) − y(A))) / V(Saltelli 2010). y는 반복의 모든 행(A, B, 모든
  AB_i) 평균으로 중심을 옮긴 출력이고, V는 A와 B 행의 분산(`ddof = 0`)입니다.
- **전체 지수 S_Ti.** mean((y(A) − y(AB_i))²) / (2V)(Jansen).

  SALib 1.6.0의 계산과 같습니다. 같은 출력에서 둘은 2.2e-16 안에서 일치합니다.
- **Morris.** 기본 효과 EE = (높은 수준의 y − 낮은 수준의 y) / Δ의 μ, μ*(|EE|의 평균), σ(`ddof = 1`).

구간이 덮는 비율, 시드 400개로 잼(Sobol, R = 8):

- 평균 0.953, 표준편차 0.950(선형 모델, N = 512);
- 분위수 0.05, 0.5, 0.95는 0.935, 0.958, 0.938;
- P(Y > 7)은 0.953;
- Ishigami의 S_1 0.968, S_2 0.973, S_T1 0.953, S_T3 0.960(N = 1024).

반복이 적은 스크램블 Sobol의 t 구간은 조금 덜 덮을 수 있습니다. 반복 오차가 정규분포가 아니기
때문입니다. 평균을 다르게 조사한 다른 측정은 0.905였으니, 명목 0.95에 대해 0.90에서 0.96쯤을
예상합니다. 라틴 하이퍼큐브의 표준편차에는 분산의 상호작용 부분에서 오는 O(1/N)의 아래쪽 치우침이
남습니다. G1은 N = 4096에서 상대 0.0036을 쟀습니다.

## 실패한 표본

리더가 거부한 문서나 실행이 예외를 낸 표본은 실패한 표본입니다. 조용히 버리지 않습니다.
`failures`는 그것을 색인, 부분, 반복, 행으로 나열하고 리더나 실행의 문구를 붙입니다.

- **`report`**(기본). 모든 출력의 통계와 지수를 보류합니다.
  `{"withheld": "<k> samples failed"}`.
- **`exclude`.** 적률, 분위수, 초과확률은 성공한 표본을 씁니다. 실패한 실행이 있는 Sobol 블록(기준 행의
  A, B, AB_i 실행)이나 Morris 궤적은 통째로 뺍니다. 그런 통계는 모두 `"conditional_on_success": true`와
  "conditional on the run succeeding: k of n samples failed and are excluded"라는 문구를 답니다. 이
  통계는 성공한 실행을 서술할 뿐, 입력 분포를 서술하지 않습니다.
  - **개수.** `samples_per_replicate`는 반복마다 추정에 쓴 표본 수를, `blocks_per_replicate`는 Sobol
    블록 수를 줍니다.
  - **크기가 다른 반복.** 크기가 다른 반복도 온전한 설계의 추정처럼 t 구간에 같은 무게로 들어갑니다.
  - **너무 적게 남은 경우.** 반복마다 성공한 표본이나 블록이 2개 이상 있어야 하고, Morris 궤적은 모두
    합쳐 2개 이상이어야 합니다. 그보다 적으면 그 통계를 개수와 함께 보류합니다.

반복 안에서 출력이 변하지 않으면(상수 출력) Sobol 지수는 정의되지 않습니다. 그때는 그 이유와 함께
지수를 보류하고, 적률은 그대로 줍니다.

- **반올림 수준만.** 출력이 반올림 수준에서만 변할 수 있습니다. 입력이 결과를 바꾸지 않는 풀이가
  상대 잡음 1e-16에서 1e-13을 내는 경우입니다. 그 지수는 뜻이 없고 S_T가 모두 1 가까이 나옵니다. 그래서
  반복의 표준편차가 1024 ε max|y|(ε = 2.2e-16, 즉 2.3e-13 max|y|) 이하이면 지수를 보류합니다. max|y|는
  그 반복의 행 전체에서 잽니다.
- **max|y|를 쓰는 이유.** 평균이 아니라 max|y|를 쓰므로, 0을 중심으로 실제로 변하는 출력은 걸리지
  않습니다. 그런 출력은 부호가 바뀌어서 퍼짐이 max|y| 정도이기 때문입니다.

## 작업자 프로세스

`uncertainty(spec, workers=N)`(`--workers N`)은 문서의 표본을
[`run_points`](sweep_point.md#점-실행-run_pointspoints--workersnone-max_nodes50_000-on_resultnone)로
작업자 프로세스 N개에서 실행합니다.

- **같은 보고서.** `uncertainty.json`은 작업자가 없을 때와 바이트 단위로 같습니다.
- **spec 키가 아님.** `workers`는 spec에 들어가지 않으므로, 작업자 4개로 멈춘 실행을 1개로, 또는 작업자
  없이 이어 갈 수 있습니다.
- **기록.** `samples.jsonl`은 표본이 끝날 때마다 받으므로, 작업자가 있으면 줄이 표본이 끝난 순서로
  들어옵니다. 이어 실행은 색인으로 읽습니다.
- **호출 가능 객체 모델**은 이 프로세스에서 한 번에 평가하므로, 호출 가능 객체와 `workers`를 함께 주면
  거부합니다.
- **요건.** 스크립트에는 그 쪽에 적은 main 가드가 필요합니다.

`uncertainty.json`은 통째로 씁니다. 먼저 `uncertainty.json.tmp`에 쓰고 이름을 바꿉니다. 중단되면 이전
파일이 남거나 파일이 없을 뿐, 반쪽 파일은 남지 않습니다.

## 이어 실행과 보고서

- **`samples.jsonl`.** `out`이 있으면 끝난 표본을 `out/samples.jsonl`에 하나씩 덧붙이고 flush합니다.
  첫 줄에는 spec과 모델의 SHA-256, 그리고 numpy와 scipy 버전이 있습니다.
- **표본이 있는 폴더.** 이어 실행이 아니면 그런 폴더는 덮어쓰지 않고 거부합니다. 이어 실행하거나, 다른
  폴더에서(또는 그 파일을 지운 뒤) 다시 시작합니다.
- **이어 실행.** `resume=True`(`--resume`)는 다이제스트를 확인하고, 기록되지 않은 표본만 실행합니다.
  마지막 `uncertainty.json`은 중단되지 않은 실행의 것과 바이트 단위로 같습니다.
  - **다른 spec.** 폴더에 다른 spec의 표본이 있으면 거부합니다.
  - **기록된 행마다 확인합니다.** 지금 설계와 비교하는 것은 행의 자리(부분, 반복, 행, 또는 궤적과
    걸음)와 입력의 SI 값입니다. 다르면 그 줄 번호와 기록된 버전, 지금 버전을 밝혀 거부합니다. 다른
    SciPy는 같은 시드에서 다른 설계를 뽑을 수 있기 때문입니다.
  - **중단된 실행.** 줄바꿈 없는 마지막 줄은 버리고 그 표본을 다시 실행합니다. 마지막 줄보다 앞의
    깨진 줄은 그 번호를 밝혀 거부합니다.
  - **호출 가능 객체의 다이제스트**는 코드가 아니라 한정된 이름입니다. 같은 이름의 함수가 이제 다른
    것을 계산해도 이어 실행은 알지 못합니다.
- **`uncertainty.json`.** 형식 `simcase-uncertainty-v1`. 담는 것:
  - spec, 그 다이제스트, 모델의 다이제스트;
  - 계획, SI 매개변수를 붙인 입력, 단위를 붙인 출력;
  - 구간과 반복 추정값을 붙인 모든 통계와 지수;
  - 실패;
  - 모든 표본(입력의 SI 값과 텍스트, 출력이나 오류);
  - numpy와 scipy 버전.
- **재현성.** 같은 spec과 시드는 바이트 단위로 같은 보고서를 줍니다. OpenBLAS 커널이 달라도 설계는
  같고, 해석 모델의 통계도 같습니다. 문서의 통계는 그 풀이의 반올림을 따르며, 여기서는 1e-12 안입니다.
  `scipy.stats.qmc`의 수열이 바뀔 수 있으므로 SciPy 버전 사이의 비트 재현성은 주장하지 않습니다. 운영체제가 다르거나
  AVX-512가 없는 x86-64 프로세서에서는 C 라이브러리나 NumPy의 exp와 log가 분포 역함수에 들어가므로 표본의 마지막
  자리가 다를 수 있으며(AVX-512가 없을 때: 로그정규와 절단 정규 표본, 시험의 설계에서 최대 8.3e-16), 시험은 거기서
  1e-12 안인지를 봅니다.

## 검증

미리 등록한 문턱입니다. Linux에서 OpenBLAS의 SkylakeX와 Haswell 커널(스레드 하나)로 쟀습니다. 해석
모델은 `uncertainty()`를 거치는 Python 호출 가능 객체입니다.

| 검사 | 문턱 | 측정 |
|---|---|---|
| G1 선형 모델, 분포 다섯 개, Sobol N = 4096, R = 8 | 평균 ≤ 1e-3 σ, 표준편차 ≤ 5e-3, S와 S_T ≤ 0.01 | 2.0e-5 σ, 3.7e-5, 1.3e-4, 1.6e-4 |
| G1 같은 것, 라틴 하이퍼큐브 | 그 두 배 | 1.8e-6 σ, 3.6e-3, 4.5e-3, 1.3e-3 |
| G2 Ishigami, Sobol N = 16384, R = 4 | S, S_T ≤ 0.015 | ≤ 2.7e-4 |
| G3 g 함수(d = 6), Sobol N = 16384, R = 4 | S, S_T ≤ 0.015; Morris μ* 순위 | ≤ 1.8e-4; 순위 충족 |
| G4 Ishigami 평균의 수렴, N = 2^8에서 2^14 | 기울기: 라틴 하이퍼큐브 ≤ −0.40, Sobol ≤ −0.85 | −0.495, −2.03 |
| G5 95 % 구간이 덮는 비율, 시드 400개 | 0.92에서 0.98(분위수와 초과확률 0.90에서 0.99) | 0.935에서 0.973 |
| G6 열 평판, T_max = T0 + qL/k 정확(P1) | 모든 표본 ≤ 1e-9 | 3.8e-12 |
| G6 라틴 하이퍼큐브 N = 256, R = 4 | 평균 ≤ 0.01 σ, 표준편차 ≤ 0.02, P(T > 322 K) ≤ 0.02 | 1.6e-3 σ; **0.0204, 등록했으나 미충족**; 3.8e-3 |
| G6 Sobol 지수 N = 128, R = 4 | S, S_T ≤ 0.05 | ≤ 5.4e-3 |
| G7 같은 시드 두 번; 커널 사이 | 같음; 해석 상대 ≤ 1e-12, 문서 상대 ≤ 1e-9 | 같음; 0; 약 1e-13 |
| G8 표본 37 뒤에 멈추고 이어 실행 | 같은 보고서, 표본마다 한 번 실행 | 같음, 표본 64개에 실행 64번 |
| G9 리더의 거부(k ≤ 0)와 예외를 내는 호출 가능 객체 | 색인과 문구로 나열, 통계는 보류나 조건부 | 충족 |
| G10 mm와 m, W/m²와 kW/m², degC와 K | 비트 단위로 같은 표본과 통계 | 같음 |
| G11 같은 출력에서 SALib 1.6.0 | S, S_T ≤ 1e-12; Morris 상대 ≤ 1e-12 | 2.2e-16; 2.5e-16 |
| G12 재료 레코드의 k ~ uniform(40, 60) W/(m K) | G6의 문턱 | 3.8e-12; 2.3e-3 σ, 3.4e-3, 6.6e-4; S와 S_T ≤ 4.8e-3 |

G6의 표준편차는 등록한 0.02에 대해 0.0204이며, 등록했으나 미충족입니다. 정확한 σ_Y는 Monte Carlo
표본 2e7개로 확인했고, 등록한 시드를 그대로 둡니다. 미충족은 치우침이 아니라 N = 256, R = 4에서
추정의 무작위 오차입니다. `studies/uncertainty_g6_attribution.py`가 평판의 정확한 출력을 호출 가능
객체로 삼아 G6의 설계로 시드 400개를 실행했습니다. 시드 31은 −0.0204를 그대로 냅니다. 추정의 치우침은
−0.0016 ± 0.0009, 퍼짐은 0.018(반복 하나는 0.036)이어서 시드의 31.5 %가 0.02를 넘습니다. 이것은 등록
뒤에 잰 것입니다. 판정은 바뀌지 않고 문턱도 그대로입니다.

시험: `tests/simcase/test_uncertainty.py`, `test_uncertainty_documents.py`,
`test_uncertainty_salib.py`, `test_uncertainty_edges.py`(검토에서 찾은 위 사례들), 그리고 `test_sweep_point.py`의 재료 사례. SALib은 의존성이 아닙니다.
`studies/uncertainty_salib_reference.py`가 한 번 실행해 그 값을 저장했습니다.

## 한계

- **입력.** 입력은 서로 독립입니다. 입력은 스칼라입니다. 표, 모델, 라이브러리 재료, 범주형 입력은
  없습니다.
- **방법.** 2차 Sobol 지수, 대리 모델, 적응 표본 추출은 없습니다.
- **실행.** 표본은 이 프로세스에서 하나씩 실행하거나, `workers`로 한 기계의 작업자 프로세스에서
  실행합니다. 원격이나 클러스터 작업자는 없습니다.
- **통계.** 통계는 요약값만이고, 장(field)의 통계는 없습니다.
- **Studio.** Studio는 아직 이 spec을 실행하지 않습니다.
