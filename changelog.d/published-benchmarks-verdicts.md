# Added

## English

- `galerkin` validation: **NAFEMS LE1 and LE10, Schäfer–Turek 2D-1 and a measured warpage, judged against criteria registered before the runs.** LE1 (P2 plane stress, σ_yy at D) reaches 92.590 MPa at n = 64 against 92.7 (−0.12 %, extrapolated 92.660); 2D-1 (Taylor–Hood, Re = 20) reaches C_D 5.579214, C_L 0.010615 and Δp 0.117525 at second order. The model of a silicon strip with a 20 µm copper film gives 0.678 µm/°C against the measured 0.700 (−3.1 %, Calabretta et al. 2021); the 10 % band is ours, since the paper states no uncertainty. LE10 (ten-node tetrahedra, σ_yy at D) reaches −5.320 MPa against −5.38 (1.1 %, met), but its point value converges at order about 0.5: the extrapolation and the shrinking-difference criteria are recorded as registered and not met. No engine code changed. [Public benchmarks](docs/packages/galerkin/public_benchmarks.md#published-values-nafems-le1-nafems-le10-schäferturek-2d-1-and-a-measured-warpage).

## 한국어

- `galerkin` 검증: **NAFEMS LE1·LE10, Schäfer–Turek 2D-1, 측정 휨을 실행 전에 등록한 기준으로 판정했습니다.** LE1(P2 평면응력, D의 σ_yy)은 n = 64에서 92.590 MPa로 92.7 대비 −0.12 %이며 외삽값은 92.660입니다. 2D-1(Taylor–Hood, Re = 20)은 2차로 수렴해 C_D 5.579214, C_L 0.010615, Δp 0.117525에 이릅니다. 20 µm 구리막을 올린 실리콘 띠 모델은 0.678 µm/°C로, 측정값 0.700(Calabretta 외 2021) 대비 −3.1 %입니다. 논문에 불확도가 없어 10 % 대역은 우리가 정했습니다. LE10(10절점 사면체, D의 σ_yy)은 −5.320 MPa로 −5.38 대비 1.1 %(충족)이지만 점 값이 약 0.5차로 수렴하므로, 외삽 기준과 차분 감소 기준은 «등록, 미충족»으로 남겼습니다. 엔진 코드는 바뀌지 않았습니다. [공개 벤치마크](packages/galerkin/public_benchmarks.md#공개-값-nafems-le1-nafems-le10-schäferturek-2d-1-측정-휨).
