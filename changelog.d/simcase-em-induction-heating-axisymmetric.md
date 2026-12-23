# Added

## English

- `simcase`: **`em.induction_heating_axisymmetric` document kind**, the steady temperature of a body of revolution heated by coaxial coils or a uniform axial field through `galerkin.induction_heating`. One way: the temperature changes no property, and temperature-dependent ones are refused. Currents are peak values. Results equal direct engine calls bit for bit, and a rod in a long solenoid agrees with closed forms. One registered check is not met: a rod of 1 µm or 1 m radius does not reproduce the 1 mm result to 1e-9, because the mesh differs. [Induction heating of a body of revolution](docs/packages/simcase/em_induction_heating_axisymmetric.md#validation).

## 한국어

- `simcase`: **`em.induction_heating_axisymmetric` 문서 종류**, 동축 코일이나 균일한 축방향 자기장으로 가열되는 회전체의 정상 온도를 `galerkin.induction_heating`으로 구합니다. 한 방향 결합입니다. 온도는 물성을 바꾸지 않으며 온도 의존 물성은 거부합니다. 전류는 최댓값입니다. 결과는 엔진을 직접 부른 값과 비트까지 같고, 긴 솔레노이드 속 막대는 닫힌 식과 맞습니다. 등록한 검사 하나는 미충족입니다. 반지름 1 µm와 1 m 막대는 메시가 달라져 1 mm 결과를 1e-9까지 재현하지 못합니다. [회전체의 유도 가열](packages/simcase/em_induction_heating_axisymmetric.md#검증).
