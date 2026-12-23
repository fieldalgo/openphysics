# Added

## English

- `simcase`: **Thermoelectric documents.** `thermoelectric.steady3d` and `thermoelectric.transient3d` run `galerkin`'s coupled Seebeck, Peltier and Thomson solve from a JSON file on a `3d` component: coolers and generators with fixed potentials, terminal currents, one external resistor, stepped currents, and the two conductivities and the Seebeck coefficient as constants or temperature tables. A temperature outside a table is refused, and the refusal says when a value looks like degrees Celsius written as kelvin. The summary states its signs. Three examples; contact resistance and Studio are not included. [Thermoelectric documents](docs/packages/simcase/thermoelectric3d.md).
- `physmat`: `seebeck_coefficient` is also a material property that documents write.

## 한국어

- `simcase`: **열전 문서.** `thermoelectric.steady3d`와 `thermoelectric.transient3d`가 제베크·펠티에·톰슨 효과를 묶은 `galerkin`의 풀이를 JSON 파일에서 `3d` 구성 요소에 실행합니다. 냉각기와 발전 소자를 고정 전위, 단자 전류, 외부 저항 하나, 계단 전류로 다루고, 두 전도도와 제베크 계수는 상수나 온도 표로 받습니다. 표 밖의 온도는 거부하며, 섭씨를 켈빈으로 적은 것으로 보이면 그렇게 알립니다. 요약에 부호의 뜻을 적습니다. 예제는 셋이고, 접촉 저항과 Studio는 들어 있지 않습니다. [열전 문서](packages/simcase/thermoelectric3d.md).
- `physmat`: `seebeck_coefficient`를 문서가 쓰는 재료 물성으로도 받습니다.
