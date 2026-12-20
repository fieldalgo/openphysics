# Added

## English

- `simcase`: **`em.induction_heating3d`, steady induction heating of a 3D component.** Stranded solenoid coils (a winding of `turns` turns over an annulus around a z-parallel axis, a real current amplitude) drive galerkin's 3D eddy currents at one `frequency`, and the time-averaged induced loss heats the same mesh with `thermal.steady3d`'s temperature, flux and convection keys, one way. The result gives the temperature, the loss density, the flux density at the coil currents, the induced power by region and each coil's resistance and inductance. A copper rod in a long solenoid converges to the skin-depth closed form: total loss within 6.1e-3 and 5.4e-3, centre temperature rise within 7.9e-3 and 2.0e-3 (skin depth equal to and half the radius) on the finest of three meshes. [3D induction heating documents](docs/packages/simcase/em_induction_heating3d.md).

## 한국어

- `simcase`: **`em.induction_heating3d`, 3D 구성 요소의 정상 유도 가열.** 다발 솔레노이드 코일(z축 평행 축 둘레 고리에 `turns`회 감은 권선, 실수 전류 진폭)이 `frequency` 하나에서 galerkin의 3D 와전류를 구동하고, 시간 평균 유도 손실이 `thermal.steady3d`의 온도·열유속·대류 키로 같은 메시를 한 방향으로 가열합니다. 결과는 온도, 손실 밀도, 코일 전류에서의 자속 밀도, 영역별 유도 전력, 코일마다 저항과 인덕턴스를 줍니다. 긴 솔레노이드 안의 구리 막대가 표피 깊이 닫힌 꼴로 수렴합니다: 세 메시 중 가장 고운 것에서 전체 손실 6.1e-3·5.4e-3, 중심 온도 상승 7.9e-3·2.0e-3 안(표피 깊이가 반지름과 같을 때와 그 절반일 때). [3D 유도 가열 문서](packages/simcase/em_induction_heating3d.md).
