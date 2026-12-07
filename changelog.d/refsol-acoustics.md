# Added

## English

- `galerkin-refsol`: **`refsol.acoustics`, closed-form time-harmonic linear acoustics.** Rigid-box modes, a tube with a velocity source and an impedance end (reflection coefficient and input impedance), a pulsating sphere in free space and inside a truncated spherical shell, and the dispersion of P1 and P2 elements on a uniform 1D mesh with the leading-term prediction of the phase error. Checked by differences of the Helmholtz and momentum equations in 50-digit arithmetic, a brute-force mode enumeration with Rayleigh quotients, intensity conservation, the shell reproducing the free field, and the Bloch eigenvalues of the assembled element cell. physmat gains the outputs `particle_velocity`, `reflection_coefficient`, `acoustic_wavenumber`, `discrete_wavenumber`, `relative_phase_error` and `accumulated_phase_error`. [refsol.acoustics](docs/packages/galerkin-refsol/acoustics.md).

## 한국어

- `galerkin-refsol`: **시간 조화 선형 음향 닫힌 꼴 `refsol.acoustics`.** 강체 상자 모드, 속도원과 임피던스 끝이 있는 관(반사 계수와 입력 임피던스), 자유 공간과 절단 구각 안의 맥동 구, 균일 1D 격자에서 P1·P2 요소의 분산과 위상 오차 선행 항 예측. 50자리 산술로 Helmholtz·운동량 식을 차분하고, 무차별 모드 열거와 Rayleigh 몫, 세기 보존, 자유 공간을 재현하는 구각, 조립한 요소 셀의 Bloch 고유값으로 확인합니다. physmat에 출력 `particle_velocity`, `reflection_coefficient`, `acoustic_wavenumber`, `discrete_wavenumber`, `relative_phase_error`, `accumulated_phase_error`가 더해집니다. [refsol.acoustics](packages/galerkin-refsol/acoustics.md).
