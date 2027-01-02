# 설계 최적화

[English](../../../../../packages/simcase/optimization.md) | **한국어**

[simcase 개요](overview.md)

`simcase.optimize`는 모델 문서의 매개변수를 범위가 있는 설계 변수로, 실행 결과 `summary.json`의 값을
목적과 제약으로 삼아 `scipy.optimize`로 탐색한다. 평가 하나하나는 보통 문서의 보통 실행이다. 곧 각
변수의 잎을 바꾼 [sweep 점](sweep_point.md)을 공개 reader로 읽고 `simcase.run`으로 실행한다. 문서
형식은 바뀌지 않는다. 최적화는 별도의 spec이 기술한다.

```python
from simcase import optimize

result = optimize({
    "model": "slab.json",
    "variables": [{"name": "L", "path": "geometry.parameters.L.value",
                   "lower": "1 mm", "upper": "50 mm", "start": "10 mm"}],
    "objective": {"variable": "L", "goal": "minimize"},
    "constraints": [{"result": "maximum_temperature", "lower": "350 K"}],
})
result.status                      # "converged"
result.optimum["texts"]["L"]       # 문서에 쓴 최적값(mm)
result.history                     # 모든 평가
result.save("out")                 # optimization.json과 최적점의 model.json
```

```bash
python -m simcase optimize spec.json              # 보고. 종료 코드 0 수렴, 1 미수렴, 2 거부
python -m simcase optimize spec.json --json -o out
python -m simcase optimize spec.json --strict     # 모델이나 실행에 인정하지 않은 경고가 있으면 종료 코드 3
```

[MCP 서버](mcp_server.md)는 같은 일을 도구 `simcase_optimize`로 제공한다.

## spec

| 키 | 값 |
|---|---|
| `model` | 모델 문서. 경로(spec이 파일이면 spec 파일 기준), 또는 Python에서 `optimize(spec, model=...)`로 넘긴 문서 dict나 `Document` |
| `variables` | `{"name", "path", "lower", "upper", "start"}`의 목록 |
| `objective` | `{"variable": 이름}`, `{"result": 경로}` 또는 `{"result": 경로, "target": 양}`. `goal`은 `minimize`(기본) 또는 `maximize` |
| `constraints` | 선택. `{"result": 경로, "lower" 또는 "upper": 양}`의 목록 |
| `method` | `COBYLA`(기본), `SLSQP`, `Nelder-Mead`(제약 없음) |
| `max_evaluations` | 최대 실행 수(기본 100). `starts`가 있으면 시작마다의 최대 실행 수 |
| `tolerance` | 척도화 좌표의 멈춤 허용치(기본 1e-6) |
| `max_nodes` | region 모델의 각 설계점이 메시를 만들 때의 절점 한도(기본 50,000, `null`이면 없음) |
| `starts` | 선택. `{"count": k, "seed": s}`, 탐색 k개(1에서 64)의 다중 시작. [다중 시작](#다중-시작) 참고 |

- **변수의 `path`**는 [`sweep_point`](sweep_point.md)가 받는 것이다. 버전 1 형상 매개변수
  (`geometry.parameters.<이름>.value`)나 physics 항목의 양 하나(`physics.heat1.thermal_conductivity`)다.
  경계 이름 아래의 양도 점까지 그대로 적는다(`physics.heat1.prescribed_temperature.via.z1`). 벡터의 한 성분(`physics.solid.traction.right[0]`)과
  한 면의 대류나 복사의 값(`physics.heat1.convection.right.heat_transfer_coefficient`)도 받는다. 범위가 양 문자열이므로 `emissivity`처럼 단위가 없는 값은
  받지 않는다.
  평면 형상 블록의 치수(`geometry.domain.xmax`)와 재료 값(`materials.<이름>.<속성>`)은 이름을 밝혀
  거부한다. 치수에는 버전 1 매개변수를 주거나, 값을 physics 항목에 쓴다. 모델의 같은 값을 가리키는 두 변수는
  경로를 어떻게 적었든 실행 전에 거부한다.
- **범위와 `start`**는 한 단위로 쓴, 잎의 양에 맞는 양 문자열이다(`"1 mm"`, `"0.05 m"`). 두 범위 모두
  필요하고 유한해야 한다. `start`의 기본값은 문서 자신의 값이고, 범위 안에 있어야 한다. 설계점은
  범위의 단위로, reader가 정확한 값으로 다시 읽는 가장 짧은 문자열로 쓴다.
- **결과 경로**는 실행 `summary.json`의 점 구분 경로이며, 그 항목은 스칼라 하나 `{"value", "unit"}`
  (단위 없는 값이면 맨 숫자)이다. 예: `maximum_temperature`, `balance.maximum_displacement`, `balance.inward_current.via.z1`. 범위와
  목표는 그 항목의 양에 맞는 단위의 양 문자열이다. 한 단위가 값이 다른 양 여럿에 맞으면(`degC` 같은
  offset 단위) `"quantity"`로 양을 밝힌다.
- **목표(target)** 목적은 ((값 − 목표) / |목표|)²를 최소화한다.

## 탐색 방식

변수는 SI에서 정확히 범위 사이 [0, 1]로 척도화한다. mm로 쓴 모델과 m로 쓴 같은 모델은 비트 단위로
똑같이 탐색된다. 점 하나는 한 번만 실행한다. 드라이버가 실행한 점을 모두 기억한다. COBYLA와
SLSQP가 제약을 받고, SLSQP는 척도화 좌표에서 유한차분(scipy 기본 간격)을 쓴다. 어느 방법도 난수를
쓰지 않고 드라이버도 쓰지 않으므로 탐색은 그대로 되풀이된다. 엔진 기울기는 없다.

## 결과

| 필드 | 뜻 |
|---|---|
| `status` | `converged`; `not_converged`(실행 예산을 다 썼거나 scipy가 성공을 알리지 않음); `infeasible`(제약을 만족하는 평가점이 없음); `run_failed`(실행이 예외를 냄. 탐색은 거기서 멈춤) |
| `message` | 이유. scipy 메시지, 예산, 또는 실패한 평가와 그 오류 |
| `optimum` | 제약을 만족하는 가장 좋은 평가점: `variables`(SI), `texts`(쓴 그대로), `objective`, `constraints`, `document`. 없으면 None |
| `history` | 모든 실행: `index`, `scaled`, `variables`, `texts`, `objective`, `constraints`, `feasible`, `status`(`ok` 또는 `failed`), `error`, 그리고 실행이 인정하지 않은 경고를 냈으면 그 코드 `warnings` |
| `scipy` | scipy 호출의 `success`, `status`, `message`, `nit` |

제약 위반이 그 범위 크기의 1e-9 이하(범위가 0이면 1의 1e-9 이하)면 제약을 만족한다. 예외를 낸 실행은
오류와 함께 기록되고 탐색은 `run_failed`로 멈춘다. 벌점 값으로 바꾸지 않는다.

`OptimizationError`(`DocumentError`)는 실행 전에 다음을 거부한다.

- 범위가 둘 다 있지 않거나 무한인 변수
- 두 단위로 쓰거나 다른 양의 단위로 쓴 범위
- `upper`보다 작지 않은 `lower`, 범위 밖의 `start`
- `sweep_point`가 거부하거나 아무것도 가리키지 않는 경로
- 모르는 방법, 제약이 있는 Nelder–Mead
- 모르는 spec 키, 겹친 변수 이름, 변수를 가리키지 않는 목적
- 1보다 작은 예산

첫 실행에서는 `summary.json`에 없거나 스칼라 하나가 아닌 결과 경로(`mesh`,
`field_shapes.temperature`)와 다른 단위의 범위를 거부한다.

## 작업자 프로세스

`optimize(spec, workers=N)`와 `simcase optimize spec.json --workers N`은 점을 작업자 프로세스 N개에서
실행한다. 작업자는
[`run_points`](sweep_point.md#점-실행-run_pointspoints--workersnone-max_nodes50_000-on_resultnone)의
것이다. 모든 OS에서 spawn으로 띄우고 BLAS 스레드를 하나씩 쓰며, 스크립트에는 `if __name__ == "__main__":`
가드가 필요하다. 병렬로 도는 것:

- **SLSQP의 기울기 점.** SciPy는 기울기 하나의 차분 점을 한꺼번에 묻는다. 풀은 그 가운데 아직 돌리지
  않은 점을 실행하고, 그 뒤 SciPy가 자기 순서대로 값을 받는다.
  - **같은 결과.** 각 점은 SciPy가 묻는 순간에 기록되므로 이력, 예산, 실패한 실행에서 멈추는 것,
    SciPy의 계산이 직렬 탐색과 같다. `optimization.json`은 작업자 수와 상관없이 바이트 단위로 같다.
  - **버전.** SciPy 1.16 이상(SLSQP의 `workers` 옵션)이 필요하다. 그보다 오래된 SciPy에서는 한 번
    경고하고 점을 하나씩 실행하며, 결과는 같다.
- **다중 시작의 시작들.** 작업자마다 탐색 하나(아래 참고).
- **그 밖에는 없음.** COBYLA와 Nelder–Mead는 점을 하나씩 묻기 때문에, 시작이 하나이면 `workers`는
  프로세스를 띄우지 않는다.

**풀.** 풀 하나가 호출 전체를 맡으므로 작업자는 기울기마다가 아니라 한 번만 뜬다(약 0.7 s). 풀은 기울기
하나의 점 수보다 많은 작업자를 갖지 않는다. 탐색이 끝나면, 예외가 나도 풀은 끝난다. 작업자는 daemon
프로세스이고 파이프가 닫히면 끝나므로, 프로그램보다 오래 살아남지 않는다.

**예산과 묻지 않은 실행.** `max_evaluations`는 기록되는 실행의 한도다. 어떤 점은 풀에서 실행됐지만
SciPy가 끝내 묻지 않을 수 있다. 기울기 점 하나가 실패하면 SciPy는 거기서 멈추는데, 그 기울기의 뒤
점들은 이미 실행된 경우다. 이런 실행은:
- 이력과 예산에 들어가지 않는다;
- 결과의 `unrecorded_runs`, 글 보고서, 명령줄 출력에서 센다;
- 많아야 기울기 하나의 점(변수 d개면 d − 1개)이다;
- `optimization.json`에는 들어가지 않는다.

**동일성과 스레드.** 바이트는 작업자 수가 몇이든 서로 같고, BLAS 스레드 하나로 돈 직렬 실행과도 같다.
SciPy가 OpenBLAS를 쓰는 곳에서 최적화기 자신의 산술은 몇 스레드로 정했든 한 스레드로 돌고, 모델 실행은
정한 스레드를 그대로 쓴다. 그래서 여러 스레드로 돈 직렬 실행도, 모델의 풀이가 같게 반올림되는 한 같은
바이트를 준다. 여러 스레드 BLAS는 큰 모델의 풀이를 작업자의 한 스레드 풀이와 다르게 반올림할 수 있고, 그
경우는 약속하지 않는다. OpenBLAS 스레드 4개로 잰 값: 절점 20,000개 평판의 시작 4개 실행은 한 스레드 실행과
바이트가 같고 시간도 같다(134 s, 전에는 133 s). 전에는 SLSQP의 작은 행렬이 스레드 수에 따라 다르게
반올림되어 뒤의 반복점이 따라 움직였다. 병렬
실행과 비트 단위로 맞아야 하는 직렬 실행을 직접 쓴 Python 프로그램에서 돌릴 때는 `OPENBLAS_NUM_THREADS=1`(과
`OMP_NUM_THREADS=1`)을 둔다. `simcase optimize`는 수를 정하지 않으면
[스레드 하나](../../guide/execution-paths.md#blas-스레드-수)로 시작한다.

**시간.** 코어 4개에서 잰 값이다. 평판을 200 × 100(절점 약 20,000개, 실행 한 번 약 0.45 s)으로 나누고
SLSQP 목표를 두었다(`studies/parallel_optimize_measurements.py`).

| 경우 | 직렬 | 작업자 2개 | 작업자 4개 |
|---|---|---|---|
| 변수 3개, 실행 28번 | 12.6 s | 10.2 s | 8.6 s |
| 변수 4개, 실행 35번 | 15.3 s | 12.2 s | 9.6 s |
| 변수 3개 경우의 시작 4개, 실행 125번 | 63.6 s | — | 21.9 s |

탐색 하나는 다중 시작보다 덜 빨라진다. 반복점 자체의 실행은 직렬로 남고, 그 기울기의 점만 함께 돌기
때문이다.

## 다중 시작

`"starts": {"count": k, "seed": s}`는 탐색 k개를 실행한다.

- **시작점.** 시작 0은 변수의 `start`에서 시작한다. 시작 1부터 k − 1은 척도화한 상자 안의 스크램블
  라틴 하이퍼큐브 점에서 시작하며, `s`로 뽑으므로 같은 시드는 같은 시작점을 준다.
- **시작마다 온전한 탐색**이고, 자기 이력과 자기 `max_evaluations`를 가진다. 전체 실행은 k ×
  `max_evaluations`가 한도다. 결과가 그렇게 밝히고(`starts.budget`, "budget: k starts × M = T runs"),
  명령줄은 첫 실행 전에 그것을 출력한다.
- **결과**는 모든 시작을 통틀어 가장 좋은 실행 가능 점이다.
  - **같으면** 낮은 시작, 그다음 먼저 한 평가가 이긴다.
  - **`status`와 `message`**는 최적점을 가진 시작의 것이다(메시지 앞에 "start s: ").
  - **어느 시작에도 실행 가능 점이 없으면** `infeasible`.
  - **모든 시작이 실패하면** 시작 0의 실패를 밝힌 `run_failed`.
  - **`starts.starts`**는 시작마다 시작점, 상태, 메시지, 평가 수, 가장 좋은 색인을 준다.
  - **이력 기록**에는 저마다의 `start`가, `optimum`에는 그 시작이 붙는다.
- **실패와 작업자.** 실행이 실패한 시작은 혼자 `run_failed`로 끝나고 나머지는 계속한다. `workers`가
  있으면 시작마다 작업자 하나에서 돌며, 보고서는 어느 시작이 먼저 끝나는지와 상관없다.
- **`starts`가 없으면** 결과는 전과 같고, 덧붙는 키가 없다.

## 검증

[`tests/simcase/test_optimize.py`](../../../../../../tests/simcase/test_optimize.py)가 닫힌 해와 비교한다.

- **열 평판**: 버전 1 형상 `xmax = L`, k = 50 W/(m K), 왼쪽 300 K, 오른쪽으로 1e5 W/m² 유입. 여기서
  선형 요소는 정확하다(T_max = 300 K + qL/k).
  - T_max ≥ 350 K에서 L 최소화(COBYLA, SLSQP)와 T_max ≤ 350 K에서 L 최대화는 둘 다
    L = k·50 K/q = 25 mm를 1e-4 안에서 준다.
  - T_max ≤ 350 K에서 L 최소화는 하한 1 mm에서 끝난다.
  - 범위를 m로 쓰면 이력이 비트 단위로 같다.
- **전도도 목표**: 같은 평판 L = 10 mm에서 T_max = 330 K는 k = qL/30 K = 33.33 W/(m K)를 1e-4 안에서
  준다(Nelder–Mead, COBYLA).
- **처짐 한도에서 외팔보 두께**: 평면 응력, L = 100 mm, E = 200 GPa, ν = 0.3, 윗면 견인력 −1e5 Pa,
  요소 0.5 mm, 처짐 ≤ 0.6 mm.
  - 최적값 4.987 mm는 같은 유한요소 모델에 대한 Brent 근과 1e-3 안에서 같다.
  - Euler–Bernoulli (3pL⁴/(2Eδ))^(1/3) = 5 mm보다 0.26 % 작다. 시험은 전단과 이산화를 위해 1 %를
    허용한다.
- **되풀이**: 같은 프로세스에서 다시 실행해도, 새 프로세스에서 실행해도 이력이 비트 단위로 같다.
- **거부와 실패**: 위의 거부 각각, reader가 거부하는 설계점, 예외를 내는 실행기, 다 쓴 예산,
  scipy가 성공을 알리지 않는 경우.
- **작업자 프로세스**([`test_optimize_workers.py`](../../../../../../tests/simcase/test_optimize_workers.py)):
  `optimization.json`은 작업자 1, 2, 4개와 BLAS 스레드 하나로 돈 직렬 실행에서 바이트 단위로 같다. SLSQP
  경우 다섯 개, 기울기 점의 실패, 다중 시작에서 OpenBLAS의 SkylakeX와 Haswell 커널로 확인했다.
  - **OpenBLAS 스레드 4개에서도** 변수 3개 다중 시작과 끝나는 순서 검사를 충족한다. SLSQP 자신의 산술을 한 스레드로
    묶은 뒤의 일이다. 그 전에는 보고서가 시작 0의 평가 24에서 처음 달랐고 뒤의 목적값이 최대 0.35 % 달랐다.
    원인은 모델의 풀이가 아니라 SLSQP의 작은 행렬이었다.
  - 상대 1.2e-10 다르던 절점 20,000개 평판의 시작 4개 보고서는 이제 스레드 1개와 4개에서 바이트 단위로 같다.
    어떤 모델에서든 병렬 실행과 맞아야 하는 직렬 실행은 한 스레드로 돌린다([작업자 프로세스](#작업자-프로세스) 참고).

## 한계

- **설계점마다 메시를 새로 만든다.** 유한요소 답이 정확하지 않은 문제에서는 요소 수가 바뀔 때 결과가
  작은 계단으로 움직인다. 외팔보에서는 상대 약 2e-4다. 그런 결과에서 유한차분 간격(SLSQP)은 일찍
  멈출 수 있다. 그때 결과는 scipy 메시지와 함께 `not_converged`이고, `converged`가 아니다. 그런
  경우에는 COBYLA를 쓰고 `status`를 확인한다.
- **너무 고운 메시가 필요한 설계점은 실패한다.** 치수가 요소 크기보다 훨씬 작아질 수 있는 범위에서는
  메시 생성기가 그 변을 라운드마다 다시 세분한다. 높이 5 mm, 요소 1 mm, 폭 1e-6 mm(1e-5, 1e-4 mm도)인
  평판은 라운드마다 경계 꼭짓점이 두 배가 되고, 라운드마다 삼각분할이 더 오래 걸린다. 그래서 region
  모델의 각 설계점은 절점 한도 `max_nodes`(기본 50,000) 아래에서 실행된다. 한도를 넘으면 메시 생성이
  `MeshLimitError`로 멈추고, 탐색은 한도를 밝힌 `run_failed`로 끝난다. 1e-6 mm 평판은 약 1분 안에 그렇게
  끝난다. 1e-9 mm는 메시 생성기가 이름을 밝혀 거부한다. 절점이 더 필요한 모델은 `max_nodes`를 올리고,
  한도를 없애려면 `null`로 둔다(그러면 그런 설계점이 몇 시간 걸릴 수 있다). 한도는 허용하는 메시를
  바꾸지 않는다. 한도 아래의 결과는 한도 없이 실행한 것과 비트 단위로 같다. region 문서가 아닌 모델은
  한도 없이 실행되고, [MCP 서버](mcp_server.md)의 실행 시간 한도는 모든 호출에 그대로 적용된다.
- **평가 하나가 실행 하나다.** 외팔보는 약 21회 실행(10 s), 평판 사례는 4–34회(1 s 미만)다.
- 제공하지 않는 것:
  - 재료 값 변수(값을 physics 항목에 쓴다)
  - 연결된 변수(변수 하나가 잎 둘에 들어감)
  - 여러 목적
  - 병렬 실행
  - 엔진 기울기
  - `summary.json` 스칼라 밖의 결과
- 방법은 scipy 1.11 이후의 것이며, Linux에서 scipy 1.18.1로 시험했다.
