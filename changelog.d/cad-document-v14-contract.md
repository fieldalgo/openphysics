# Added

## English

- `simcase`: **Contract draft for CAD document version 14: temperature-dependent materials and coupled solves (stage 7b).** It covers temperature tables for electrical conductivity, Young's modulus and thermal expansion, linear between points and refused outside their range. A `joule` study with a conductivity table is solved by Picard iteration, with a convergence test, an iteration limit and the new refusals `CAD_COUPLING` and `CAD_MATERIAL_RANGE`. Thermo-elasticity uses the modulus at each element's temperature and the integral of the expansion coefficient. Records of coupled runs (`cad-joule-v3`, `cad-structural-v3`) keep the iteration history. A document without a table gives version 13's records to the bit. The draft also lists independent references and questions for review. Nothing is implemented yet. [CAD document version 14](docs/packages/simcase/cad_document_v14.md).

## 한국어

- `simcase`: **CAD 문서 버전 14(온도에 따르는 재료와 연성 풀이, 7b단계)의 계약 초안.** 전기 전도도, 영률, 열팽창의 온도 표를 다루며, 표는 점 사이에서 선형이고 범위 밖은 거부합니다. 전도도 표가 있는 `joule` 스터디는 수렴 판정, 반복 한도, 새 거부 `CAD_COUPLING`과 `CAD_MATERIAL_RANGE`를 갖춘 Picard 반복으로 풉니다. 열탄성은 요소 온도에서의 탄성률과 팽창 계수의 적분을 씁니다. 연성 실행의 기록(`cad-joule-v3`, `cad-structural-v3`)은 반복 이력을 담습니다. 표가 없는 문서는 버전 13의 기록을 비트까지 줍니다. 독립 기준과 검토할 질문도 적었습니다. 아직 구현은 없습니다. [CAD 문서 버전 14](packages/simcase/cad_document_v14.md).
