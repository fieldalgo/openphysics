# Changed

## English

- `galerkin` docs: **causes of unmet criteria in 3D magnetostatics, Stokes and Navier–Stokes, measured after the verdicts.** Each experiment and its decision rule were fixed before the run. Verdicts and thresholds are unchanged. The case scripts are `tests/galerkin/magnetostatics3d_causes.py`, `stokes3d_causes.py` and `navier_stokes3d_causes.py`, and `test_unmet_causes_flow_magnetostatics3d.py` asserts the cheap diagnostics.
  - **Explained:**
    - T1 toroid: an ordinary discretization error; n = 56 and 70 give −6.38e-3 and −4.11e-3, within 11 % of the prior fit.
    - P2 two-magnet force: mesh-realization noise. A 2 % change of mesh size moves the force up to 2.8 %, 3.9–7.5 times the ladder's steps.
    - Layered boxes: κ grows with the contrast; the registered case is 15–25 times above the decidability limit.
    - Stokes MINRES growth: SuperLU's ILU fill cap binds at n = 16 (κ 73, against 1.28 with the cap lifted).
    - Stokes duct flow rate: order 3.2–3.6 with a large constant; the P2 interpolant alone misses by 5.2e-5.
    - Navier–Stokes GMRES growth: both the velocity V-cycle and LSC itself degrade with h; K4' did not measure the Schur approximations themselves.
  - **Located or tested, cause not identified:**
    - M1 at 2.5 T: the error sits in the air share, the same at 1.3 kA.
    - M2(a): the error sits in the iron sleeve; the jitter test was not decided, for the 3D error and for the 3D − 2D clause.
    - P3 sphere over a μ = ∞ plane: the registered ladder reproduced; the jitter test was not decided.
  - **Refuted, cause not identified:** the pressure-scale MINRES injection; the spectrum does not follow the two-interval bound.

## 한국어

- `galerkin` 문서: **3D 정자기, Stokes, Navier–Stokes에서 미충족 기준의 원인을 판정 뒤에 측정했습니다.** 각 실험과 판정 규칙은 계산 전에 정했고, 판정과 문턱은 그대로입니다. 사례 스크립트는 `tests/galerkin/magnetostatics3d_causes.py`, `stokes3d_causes.py`, `navier_stokes3d_causes.py`이며, 가벼운 진단은 `test_unmet_causes_flow_magnetostatics3d.py`가 확인합니다.
  - **설명됨:**
    - T1 토로이드: 평범한 이산화 오차입니다. n = 56, 70에서 −6.38e-3, −4.11e-3으로 사전 맞춤과 11 % 안에서 맞습니다.
    - P2 두 자석 힘: 메시 실현 잡음입니다. 메시 크기를 2 % 바꾸면 힘이 최대 2.8 % 움직여, 사다리 간격의 3.9–7.5배입니다.
    - 층 상자: κ가 대비와 함께 커져, 등록 사례는 판정 가능 한계보다 15–25배 위입니다.
    - Stokes MINRES 증가: n = 16에서 SuperLU ILU의 fill 상한이 걸립니다(κ 73, 상한을 풀면 1.28).
    - Stokes 관 유량: 차수는 3.2–3.6이지만 상수가 크고, P2 보간만으로도 5.2e-5를 빗나갑니다.
    - Navier–Stokes GMRES 증가: 속도 V-cycle과 LSC 자체가 함께 h에 따라 나빠지며, K4'는 Schur 근사 자체를 재지 않았습니다.
  - **위치를 찾거나 시험했고 원인은 밝히지 못함:**
    - 2.5 T의 M1: 오차가 공기 몫에 있고 1.3 kA에서도 같습니다.
    - M2(a): 오차가 철 슬리브에 있고, 지터 시험은 3D 오차와 3D − 2D 조항 모두 판정 안 됨입니다.
    - P3 μ = ∞ 평면 위 구: 등록 사다리를 재현했고, 지터 시험은 판정 안 됨입니다.
  - **반박됨, 원인은 밝히지 못함:** 압력 배율 MINRES 주입. 스펙트럼이 두 구간 한계를 따르지 않습니다.
