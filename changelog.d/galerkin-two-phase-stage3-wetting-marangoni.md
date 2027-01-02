# Added

## English

- `galerkin`: **Two-phase flow (`galerkin.level_set`) gains a balanced surface-tension force, redistancing to the P2 zero curve, a refused step above the capillary bound, Navier slip, a static contact angle and Marangoni flow with a prescribed temperature.**
  - `surface_tension_force="balanced"` holds a resting circle at rest to 9e-16, and carries Hysing's test case 1 within 0.11%.
  - `redistancing="p2_closest"` tries every candidate closest point, so a change of the level set at the rounding changes it at the rounding (post hoc, amendment 5: 5.6e-16 against 7e-6 with a single start).
  - A step above `sqrt(rho_mean h^3/(2 pi sigma))` is refused by name; `capillary_time_step="warn"` runs it.
  - `navier_slip`, `wall_velocity`, `contact_angle` and `surface_tension_temperature_derivative` with `reference_temperature` and `temperature` add wetting and thermocapillary flow, with `redistance_fallbacks` and `contact_lines` in the result.
  - A slip wall without `contact_angle` that the contour meets, at the start or later, warns once with the time of first contact, because its angle is not prescribed.
  - With `contact_angle` no angle is guaranteed: the interface can break up at the wall, most often when the drop starts far from the angle. The run warns at the step where that shows, for an angle outside 60–110°, when the curve sags at the wall, and when drops merge there.
  - Registered, not met:
    - the stage-3 curvature band check (B8);
    - the redistance-every-step variant of the oscillating drop (D1);
    - the L2 error of the two-layer cell with unequal viscosities (MA2b 5.6%, MA2d 4.2%).
  - The static contact angle, moving contact lines and migrating drops have no judged gate.
  - [Level sets and two-phase flow](docs/packages/galerkin/level_set.md#stage-3-balanced-force-redistancing-to-the-p2-curve-the-step-bound).

## 한국어

- `galerkin`: **2상 유동(`galerkin.level_set`)에 균형 표면장력, P2 영 곡선으로의 재거리화, 모세관 한계를 넘는 걸음의 거부, Navier 미끄럼, 정적 접촉각, 정해진 온도의 Marangoni 유동이 더해집니다.**
  - `surface_tension_force="balanced"`는 정지한 원을 9e-16까지 정지시키고, Hysing 시험 1을 0.11% 안에서 풉니다.
  - `redistancing="p2_closest"`는 후보 최근접점을 모두 시도하므로, level set이 반올림만큼 바뀌면 결과도 반올림만큼만 바뀝니다(사후, 개정 5: 시작점 하나일 때 7e-6, 이제 5.6e-16).
  - `sqrt(rho_mean h^3/(2 pi sigma))`를 넘는 걸음은 이름 있는 오류로 거부하며, `capillary_time_step="warn"`이면 돌립니다.
  - `navier_slip`, `wall_velocity`, `contact_angle`, 그리고 `reference_temperature`·`temperature`와 함께 쓰는 `surface_tension_temperature_derivative`가 젖음과 열모세관 유동을 더하고, 결과에 `redistance_fallbacks`와 `contact_lines`가 생깁니다.
  - `contact_angle` 없는 미끄럼 벽에 경계선이 닿으면(처음이든 실행 중이든) 각이 정해지지 않으므로 첫 접촉 시각과 함께 한 번 경고합니다.
  - `contact_angle`을 주어도 보장되는 각은 없습니다. 경계면이 벽에서 부서질 수 있고, 방울이 그 각에서 먼 각으로 출발할 때 가장 잦습니다. 부서짐이 드러난 걸음에, 60–110° 밖의 각에, 벽에서 곡선이 처질 때, 벽에서 방울이 합쳐질 때 경고합니다.
  - 등록됨, 미충족:
    - 3단계 곡률 띠 검사(B8);
    - 진동하는 방울의 걸음마다 재거리화 변형(D1);
    - 점성이 다른 2층 칸의 L2 오차(MA2b 5.6%, MA2d 4.2%).
  - 정적 접촉각, 움직이는 접촉선, 이동하는 방울에는 판정한 관문이 없습니다.
  - [Level set과 2상 유동](packages/galerkin/level_set.md#3단계-균형-힘-p2-곡선으로의-재거리화-걸음-한계).
