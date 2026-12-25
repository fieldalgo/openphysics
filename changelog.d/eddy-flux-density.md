# Fixed

## English

- `galerkin`, `simcase`: **3D transient eddy currents keep the flux density after long steps under a voltage.** The vector potential then becomes almost only a gradient in the conductors, and its rounding hid the flux density of `solve_transient_eddy_current_3d` and `solve_circuit_eddy_current_3d`, and the magnetic energy with it. Where that rounding could be more than 1e-9 of the largest flux density, it is now computed again from the electric field and the coil currents. On 4,000 random problems with extreme conductivities and steps, 11 instead of 566 transient flux densities and none instead of 343 of a circuit are more than 1e-6 off. The field beside a coil on a voltage in series with a very large resistance, which was lost in the same way, is right too. Otherwise the other results are unchanged to the last bit. A `ConductorPotentialWarning` also names the electric field in the conductors, and the voltages and currents of the coils, of a transient solve where these are only rounding. Saturable iron and `hx-pcg` keep the previous flux density and its warning. [Formulation](docs/packages/galerkin/transient_eddy_current_3d.md#formulation).

## 한국어

- `galerkin`, `simcase`: **3D 과도 와전류가 전압이 걸린 긴 걸음 뒤에도 자속밀도를 잃지 않습니다.** 그때는 벡터 퍼텐셜이 도체 안에서 거의 기울기뿐이 되어, `solve_transient_eddy_current_3d`와 `solve_circuit_eddy_current_3d`의 자속밀도와 자기 에너지가 그 반올림에 묻혔습니다. 이제 그 반올림이 가장 큰 자속밀도의 1e-9를 넘을 수 있으면 전기장과 코일 전류에서 다시 구합니다. 전도율과 걸음이 극단적인 무작위 문제 4,000개에서 1e-6 넘게 틀린 자속밀도가 과도 풀이는 566개에서 11개로, 회로에 연결한 풀이는 343개에서 0개로 줄었습니다. 아주 큰 저항과 직렬로 전압을 건 코일 옆의 장도 같은 식으로 묻혔는데, 이제 맞습니다. 그 밖의 결과는 마지막 비트까지 같습니다. 과도 풀이에서 도체의 전기장이나 코일의 전압과 전류가 반올림뿐이면 `ConductorPotentialWarning`이 그것도 이름을 들어 알립니다. 포화 철과 `hx-pcg`는 전의 자속밀도와 경고를 그대로 씁니다. [정식화](packages/galerkin/transient_eddy_current_3d.md#정식화).
