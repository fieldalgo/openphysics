# Added

## English

- `simcase`: **Finite-strain J2 plasticity documents (`mechanics.finite_strain_plasticity3d`).** A type of the kind `mechanics_nonlinear3d` that runs `galerkin`'s finite-strain J2 plasticity (F = Fe Fp, Hencky elasticity, linear isotropic hardening) on one `3d` component along load factors: supports, prescribed displacements, dead nominal traction and a body force; ten-node tetrahedra with the mean dilatation by default (`element_order` 2, unlike `mechanics.plasticity3d`); spherical cavities curved at order 2. Kinematic hardening and gauge pressure are refused by name. A path that stops raises `E-PATH-STOPPED` with the converged part as `error.partial`; `simcase run` saves it and exits 2. At order 1, `W-P1-LOCKING` warns past ten yield strains. `save()` also writes `force_displacement.csv`. Examples `finite_plasticity_bar_stretch` and `finite_plasticity_cavity_block`; Studio does not open the type. [3D finite-strain plasticity documents](docs/packages/simcase/mechanics_finite_plasticity3d.md).

## 한국어

- `simcase`: **대변형 J2 소성 문서(`mechanics.finite_strain_plasticity3d`).** 종류 `mechanics_nonlinear3d`의 형식으로, `galerkin`의 대변형 J2 소성(F = Fe Fp, Hencky 탄성, 선형 등방 경화)을 `3d` 구성 요소 하나에서 하중계수를 따라 풉니다: 지지, 지정 변위, 사하중 공칭 견인력, 체적력; 기본은 평균 팽창을 쓰는 10절점 사면체(`element_order` 2, `mechanics.plasticity3d`와 다름); 차수 2에서 구형 공동을 곡면으로 다룸. 이동 경화와 게이지 압력은 이름으로 거부합니다. 멈춘 경로는 수렴한 부분을 `error.partial`로 담아 `E-PATH-STOPPED`를 내고, `simcase run`은 그것을 저장한 뒤 종료 코드 2를 냅니다. 차수 1에서는 항복 변형률 10배를 넘으면 `W-P1-LOCKING`이 경고합니다. `save()`는 `force_displacement.csv`도 씁니다. 예제 `finite_plasticity_bar_stretch`, `finite_plasticity_cavity_block`; Studio는 이 형식을 열지 않습니다. [3D 대변형 소성 문서](packages/simcase/mechanics_finite_plasticity3d.md).
