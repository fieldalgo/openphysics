# Taylor–Hood 사면체 위 3D Stokes 유동

[English](../../../../../packages/galerkin/stokes3d.md)

`galerkin.stokes3d.solve_stokes_3d`는 정상 비압축 크리핑 유동을 3D에서 풉니다.

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2

곧은 사면체 위에서 P2 속도와 P1 압력(Taylor–Hood)을 쓰며, 2D [`solve_stokes`](stokes.md)의 계약을 따릅니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.stokes3d import solve_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_stokes_3d(
    mesh, dynamic_viscosity=1.0,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (2.0, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.volumetric_flow_rate["x1"]
```

## 정식화

- **형식과 경계.** 대칭 기울기 형식이라 자연 경계 조건이 물리적 traction `sigma n = (-p I + 2 mu eps(u)) n`입니다.
  traction 0은 무응력이고, `-p_out n`은 압력 출구입니다.
- **속도 지정.** `prescribed_velocity`는 상수 벡터나 절점 좌표를 받는 callable로 태그 면의 모든 P2 절점을
  고정합니다. `None`인 성분은 자유로 남고 그 traction 성분은 자연 경계가 됩니다. 축 정렬 면의
  `(None, None, 0)`은 slip 벽입니다.
- **압력 게이지.** 전 경계에서 모든 성분을 지정하면 압력 평균을 0으로 두고(라그랑주 승수 하나), 경계 순유량이
  0이 아니면 거부합니다.
- **점도, 메시, 하중.** `dynamic_viscosity`는 양의 상수나 영역 표입니다. `mesh`는 `Mesh3D`(내부에서 P2로
  올림)나 `QuadraticMesh3D`입니다. 체적력과 traction은 접힌 Gauss–Legendre 규칙(체적 5 × 5 × 5, 면 6 × 6)으로
  적분합니다.
- **결과.** `Stokes3DResult`에는 꼭짓점과 변 중점의 속도, 꼭짓점의 압력이 있습니다. 면 태그별 바깥 방향
  `volumetric_flow_rate`, 면 중심의 `wall_shear_stress`(`-sigma n`의 접선 성분), W 단위의
  `viscous_dissipation`도 줍니다.
- **풀이.** 안장점 계를 희소 LU(COLAMD 순서, 정밀화 2회)로 풉니다.

거부하는 경우:
- 2가 아닌 요소 차수: 같은 차수 P1–P1은 이산 inf-sup 조건을 깹니다.
- 네 꼭짓점이 모두 완전 고정 속도인 사면체(국소 inf-sup 상실). box 메시는 벽 모서리를 따라 이런 사면체를 가지므로
  나눠야 합니다(검증 참고).
- 전 경계 지정에서 순유량이 0이 아닌 경우
- 미지수 300,000개 초과
- 연결되지 않은 메시, 외부가 아니거나 빈 태그, 모든 성분이 `None`인 태그
- 0 이하 점도, 물리량에 준 문자열(TypeError)

P2 기저, 점성 강성, 사면체 기하는 galerkin 2차 탄성에서 읽기만 하며, 어댑터 하나 `galerkin/_stokes3d_adapter.py`를
거칩니다.

## 한계

- Stokes만 다룹니다. 관성(Navier–Stokes), 과도, 곡면 P2, 축 정렬이 아닌 면의 slip, 주기 경계, 반복 풀이는
  없습니다.
- **직접 풀이의 메모리.**
  - n = 16 제조해(미지수 115,700)에서 617 s, 최대 8.7 GB를 쟀습니다.
  - n = 16 정사각 덕트(약 2.2e5)는 15 GB 한도를 넘었습니다.
  - 미지수 300,000 거부는 메모리 측정 없이 정했습니다. 그래서 그보다 작은 3D Stokes 계도 15 GB 기계에서는
    거부 전에 메모리가 모자랄 수 있습니다.
- Taylor–Hood는 약하게만 발산이 0이고 국소적으로는 아닙니다. 요소별 `div u` 적분은 `|u| h^2`의 약 1e-2입니다
  (덕트, n = 4).

## 검증

사례와 판정 기준은 코드와 결과 전에 등록했습니다. 결과 전에 개정이 두 번 있었습니다.
- **모서리 분할.** D1·D2의 box 메시에는 두 모서리를 따라 네 꼭짓점이 모두 벽 위인 사면체가 있습니다(메시마다
  24–192개). 각각을 무게중심에서 넷으로 나눴습니다.
- **닫힌 꼴 traction.** 입·출구 traction은 닫힌 꼴 `sigma n` 전체(압력과 전단)입니다.

사례:
- **D1 직사각 덕트 Poiseuille:** L = 2, 단면 1 × b(b = 1, 0.5), mu = 1, G = 1. 정확해는 10,001항 푸리에
  급수이고, 절단 꼬리는 중심 속도의 1e-8 미만입니다.
- **D2 3D 제조해:** 단위 정육면체, `u = w/mu`, `w = curl(phi, 0, phi)`,
  `phi = (x - 1/2)^2 sin(pi x) sin(pi y) sin(pi z)`, `p = cos(pi x) sin(pi y) z`. Dirichlet 면 다섯 개와 z1의
  traction입니다. mu = 1, 그리고 x = 1/2에서 나뉘는 mu = (1, 3)이며, 거기서 응력은 연속입니다.
- **E1 압출 평면 Poiseuille:** y는 no-slip, z는 slip, x는 닫힌 꼴 traction입니다.

상대 오차와 관측 차수(가장 고운 쌍 8 → 16; 판정 ≥ 2.8, ≥ 1.8, ≥ 1.8):

| 사례 | n = 16: 속도 L2, H1, 압력 | 차수 8 → 16 | 결과 |
|---|---|---|---|
| D2, mu = 1 | 8.7e-4, 1.0e-2, 1.6e-2 | 3.02, 1.98, 2.92 | 통과 |
| D2, mu = (1, 3) | 8.7e-4, 1.0e-2, 1.6e-2 | 3.01, 1.97, 2.92 | 통과 |
| D1, b = 0.5 | 6.0e-4, 1.1e-2, 7.6e-5 | 2.84, 1.81, 2.44 | 차수 통과 |
| D1, b = 1 | n = 16 평가 불가(메모리) | 4 → 8, 판정 아님: 2.83, 1.80, 2.46 | 평가 불가 |

- **유량.** n = 16에서 판정은 ≤ 1e-4였습니다. 종횡비 2 덕트는 −1.17e-4라 **이 조항은 미충족**입니다(예측 약
  1e-5). 실패 단언은 배치 밖 별도 커밋에 둡니다. n = 16 정사각 덕트와 그 벽 전단 보고는 평가 불가입니다.
- **E1.** 정확합니다: 속도 2.4e-15, 압력 6.7e-16(각 척도 대비), z = 0, 0.25, 0.5 단면 ≤ 2.4e-15. 맞는 삼각형
  위 2D `solve_stokes`는 4.0e-15입니다.
- **항등식.** 약 발산 ≤ 3.1e-16. 전역 발산과 순유량의 차 ≤ 6.2e-16 × `int |u.n|`. 에너지 항등식(소산 대 하중·반력
  일률) ≤ 5.0e-16.
- **inf-sup(보고).** beta_h는 0.323, 0.328(닫힌 정육면체, n = 2, 4)과 0.258, 0.269(열린 덕트)입니다. 예측
  0.2–0.45 안이고 줄지 않습니다.
- **독립 비교.** 글로 쓴 정의만 보고 같은 메시·자료·구적으로 맹검 계산한 scikit-fem P2–P1 풀이
  (`tests/galerkin/reference_values/scikit-fem/stokes3d_taylor_hood.json`)와 4.9e-15(덕트), 6.0e-15(제조해),
  3.3e-15(압출)까지 맞습니다. 문턱은 1e-10이고, 양쪽 반올림 바닥(≤ 4.5e-15)에서 값 전에 정했습니다. 메시 해시를
  먼저 확인합니다.
- **시험 시간.** 기본 실행은 약 2.5분입니다. n = 16 단계는 slow 작업에 있고, 각 약 10분, 9 GB입니다.
