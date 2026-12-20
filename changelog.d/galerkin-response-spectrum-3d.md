# Added

## English

- galerkin: **response spectrum analysis of 3D solids**. `galerkin.response_spectrum3d.solve_response_spectrum_3d` takes a seismic or shock design spectrum along one base direction: Sa or Sd against frequency or period, given as a `DesignSpectrum`. It returns the peak modal displacement, stress, support reaction and base shear, combined by SRSS or CQC (Der Kiureghian correlation). It also gives effective-mass ratios, the mass captured and an optional missing-mass correction. `cqc_correlation` reproduces Table I of Wilson, Der Kiureghian and Bayo (1981). A single oscillator and a two-storey shear building match closed forms, and a cantilever converges to Euler–Bernoulli effective masses. One registered criterion is not met: the K-orthogonality of the missing-mass residual, limited by eigenvector accuracy. physmat registers period, spectral_acceleration, spectral_displacement and zero_period_acceleration. [Usage, validation and limits](docs/packages/galerkin/response_spectrum3d.md).

## 한국어

- galerkin: **3D 고체의 응답 스펙트럼 해석**. `galerkin.response_spectrum3d.solve_response_spectrum_3d`는 바닥 방향 하나를 따라 지진이나 충격의 설계 스펙트럼을 받습니다. 스펙트럼은 진동수나 주기에 대한 Sa 또는 Sd이며 `DesignSpectrum`으로 줍니다. 모드 최대 변위·응력·지점 반력·밑면 전단을 SRSS나 CQC(Der Kiureghian 상관)로 조합해 돌려줍니다. 유효 질량 비율, 잡은 질량, 누락 질량 보정 선택도 줍니다. `cqc_correlation`은 Wilson, Der Kiureghian, Bayo(1981)의 Table I을 재현합니다. 단자유도 진동자와 2층 전단 건물은 닫힌 꼴과 맞고, 외팔보는 Euler–Bernoulli 유효 질량으로 수렴합니다. 등록한 기준 하나, 누락 질량 나머지의 K-직교성은 고유 벡터 정확도 때문에 미달입니다. physmat에 period, spectral_acceleration, spectral_displacement, zero_period_acceleration을 등록했습니다. [사용법, 검증, 한계](packages/galerkin/response_spectrum3d.md).
