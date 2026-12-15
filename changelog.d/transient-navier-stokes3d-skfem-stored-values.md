# Added

## English

- `galerkin`: `tests/galerkin/test_crosscheck_skfem_transient_navier_stokes3d.py` compares `galerkin.transient_navier_stokes3d` with stored values of an independent scikit-fem Taylor–Hood solve of an impulsively started smooth-lid cavity (Re 100, unit cube, 20 steps), at `1e-10`. The registered comparison was not met: the first independent run under-integrated the degree-5 convection term (scikit-fem's 14-point rule), and its values differed by `4.3e-4` (velocity) and `1.0e-3` (pressure). The stored values are the same tool's rerun with an exact rule, made after that comparison; the product agrees with them to `4.0e-14` and `3.8e-14` (post hoc). [3D transient Navier–Stokes flow](docs/packages/galerkin/transient_navier_stokes3d.md#validation).

## 한국어

- `galerkin`: `tests/galerkin/test_crosscheck_skfem_transient_navier_stokes3d.py`가 `galerkin.transient_navier_stokes3d`를 독립 scikit-fem Taylor–Hood 풀이의 저장값(충격 출발 매끈한 덮개 공동, Re 100, 단위 정육면체, 20단계)과 `1e-10`으로 비교합니다. 등록 비교는 미충족이었습니다. 첫 독립 실행이 차수 5 대류항을 덜 적분해(scikit-fem의 14점 규칙) 속도 `4.3e-4`, 압력 `1.0e-3` 차이가 났습니다. 저장값은 그 비교 뒤에 같은 도구를 정확한 규칙으로 다시 돌린 값이고, 제품과 `4.0e-14`, `3.8e-14`로 맞습니다(사후). [3D 과도 Navier–Stokes 유동](packages/galerkin/transient_navier_stokes3d.md#검증).
