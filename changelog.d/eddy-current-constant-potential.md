# Fixed

## English

- `galerkin`: **2D eddy currents with a return conductor are right at low frequencies.** With `ground`, `impedance_matrix` and `solve_eddy_current` lost digits to a large constant in the vector potential, without a word: for two 1.7 µm copper traces the inductance and the magnetic energy were 2 % off at 1 kHz and −7 times the value at 50 Hz, and for 17 µm traces the inductance was three times too large at 1 Hz. At still lower frequencies the flux density, the loss and the resistance were wrong as well. The constant is now taken out of the solve; on 360 random problems everything agrees with a 300-bit solution to 1e-9. Solves with flux walls had this only in the magnetic energy, where the walls hold a large constant (transient and circuit-coupled 2D runs) or an applied field lies on a mesh far from the origin; the energy is now summed element by element. Results that were right change by rounding. [Formulation](docs/packages/galerkin/eddy_current.md#formulation).

## 한국어

- `galerkin`: **귀로 도체가 있는 2D 와전류가 낮은 주파수에서도 맞습니다.** `ground`를 주면 `impedance_matrix`와 `solve_eddy_current`가 벡터 퍼텐셜의 큰 상수 때문에 아무 말 없이 자릿수를 잃었습니다. 폭 1.7 µm 구리 도체 둘에서 인덕턴스와 자기 에너지가 1 kHz에서 2 %, 50 Hz에서 참값의 −7배로 틀렸고, 17 µm에서는 1 Hz의 인덕턴스가 세 배였습니다. 주파수가 더 낮으면 자속밀도, 손실, 저항도 틀렸습니다. 이제 그 상수를 빼고 풉니다. 무작위 문제 360개에서 모든 값이 300비트의 해와 1e-9 안에서 같습니다. 자속 벽이 있는 풀이는 자기 에너지만 틀렸습니다. 벽 값에 큰 상수가 있거나(과도와 회로 결합 2D) 원점에서 먼 메시에 외부 자기장을 걸 때입니다. 이제 에너지를 요소마다 셉니다. 맞던 결과는 반올림만큼 달라집니다. [정식화](packages/galerkin/eddy_current.md#정식화).
