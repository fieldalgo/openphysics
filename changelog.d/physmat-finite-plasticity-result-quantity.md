# Added

## English

- `physmat`: **`inverse_plastic_right_cauchy_green`.** The registry gains the inverse plastic right Cauchy–Green tensor Cp⁻¹ of finite-strain plasticity: dimensionless, a tensor, place `result`. simcase's `mechanics.finite_strain_plasticity3d` documents save it. Two diagnostic codes join the closed list (77): `E-PATH-STOPPED`, a load path that stopped before its last factor, and `W-P1-LOCKING`, linear tetrahedra under large isochoric plastic flow.

## 한국어

- `physmat`: **`inverse_plastic_right_cauchy_green`.** 레지스트리에 대변형 소성의 역 소성 오른쪽 Cauchy–Green 텐서 Cp⁻¹가 더해집니다. 무차원 텐서이고 자리는 `result`입니다. simcase의 `mechanics.finite_strain_plasticity3d` 문서가 이를 저장합니다. 닫힌 진단 코드 목록(77개)에 둘이 더해집니다. 마지막 계수 전에 멈춘 하중 경로 `E-PATH-STOPPED`와, 큰 등적 소성 흐름의 선형 사면체 `W-P1-LOCKING`입니다.
