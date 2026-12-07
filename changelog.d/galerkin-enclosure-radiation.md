# Added

## English

- `galerkin`: **steady 2D heat takes radiation between surfaces.** `solve_steady_heat(..., enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": K or None})` lets boundary edges exchange radiation as a grey diffuse enclosure: a closed convex cavity, or an open arrangement whose remaining view sees black surroundings. View factors use the crossed-strings rule; the radiosity system is solved with the Newton solve of surface radiation, and the result adds radiosity and view factors. An obstacle inside a cavity, non-convex cavities, axisymmetric and 3D enclosures are not supported. Verified against closed forms, an independent view-factor quadrature, a Nyström solution for grey plates and scikit-fem. [Radiation between surfaces](docs/packages/galerkin/thermal_radiation.md#radiation-between-surfaces).

## 한국어

- `galerkin`: **정상 2D 열전도가 면 사이 복사를 받습니다.** `solve_steady_heat(..., enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": K 또는 None})`로 경계 변들이 회색 확산 밀폐로서 복사를 주고받습니다: 닫힌 볼록 공동, 또는 나머지 시야가 흑체 주변을 보는 열린 배치. 시야 인자는 crossed-strings 규칙으로 구하고, radiosity 연립은 표면 복사의 Newton 풀이로 함께 풀며, 결과에 radiosity와 시야 인자가 더해집니다. 공동 안 장애물, 비볼록 공동, 축대칭·3D 밀폐는 지원하지 않습니다. 닫힌 꼴, 독립 시야 인자 구적, 회색판 Nyström 해, scikit-fem으로 검증했습니다. [면 사이 복사](packages/galerkin/thermal_radiation.md#면-사이-복사).
