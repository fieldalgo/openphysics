# Added

## English

- `galerkin`: **transient 3D heat takes surface radiation to the surroundings.** `solve_transient_heat_3d` accepts `radiation={face tag: (emissivity, ambient_temperature)}` with constant values; every backward-Euler interval is solved by Newton's method on the exact tangent, and the result adds the outward radiative heat rate per interval and the Newton residuals. Every emissivity 0 gives the solve without radiation bit for bit; thermal contact is refused with radiation. Verified against the exact radiative cooling of a lumped cube (first order in time), the 2D slab (second order) and scikit-fem (2e-15). [Transient 3D radiation](docs/packages/galerkin/thermal_radiation.md#transient-3d).

## 한국어

- `galerkin`: **과도 3D 열전도가 주변으로의 표면 복사를 받습니다.** `solve_transient_heat_3d`가 상수 값의 `radiation={면 태그: (emissivity, ambient_temperature)}`를 받습니다. 후진 Euler 구간마다 정확한 접선의 Newton으로 풀고, 결과에 구간별 외향 복사 열량과 Newton 잔차가 더해집니다. 모든 방사율이 0이면 복사 없는 풀이와 비트까지 같고, 복사와 함께 열접촉은 거부합니다. 집중 용량 정육면체의 정확한 복사 냉각(시간 1차), 2D 슬래브(2차), scikit-fem(2e-15)으로 검증했습니다. [과도 3D 복사](packages/galerkin/thermal_radiation.md#과도-3d).
