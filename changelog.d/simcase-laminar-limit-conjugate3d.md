# Added

## English

- `simcase`: **`thermal.conjugate3d` says when its coolant is past the laminar range in a straight duct.** When the fluid is one round or rectangular duct, the summary gives `duct_flow` and the run warns `W-LAMINAR-LIMIT` above a Reynolds number of 2300, as the 2D kind does. A flow that does not converge there is refused with its Reynolds number. No result changes. [Conjugate heat documents](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **`thermal.conjugate3d`가 곧은 덕트의 냉각 유동이 층류 범위를 넘었을 때 알립니다.** 유체가 원형이나 직사각형 덕트 하나이면 2D 종류처럼 요약이 `duct_flow`를 주고, 레이놀즈 수 2300을 넘으면 `W-LAMINAR-LIMIT`으로 경고합니다. 거기서 수렴하지 않는 유동은 레이놀즈 수와 함께 거부합니다. 결과는 바뀌지 않습니다. [켤레 열전달 문서](packages/simcase/conjugate_heat.md).
