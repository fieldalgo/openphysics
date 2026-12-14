# Added

## English

- `simcase`: **Studio edits the temperature tables and couplings of CAD document version 14.** `setMaterialProperty` sets electrical conductivity, Young's modulus or thermal expansion to a table `{kelvin, values}` and back to a number, and `materialTable` reads a property's table. `addStudy` and `editStudy` take a `joule` or `thermo_structural` study's `coupling`, written in order without fields at their defaults; a kind change keeps the coupling fields the new kind takes. A length-unit change leaves tables and couplings unchanged.

## 한국어

- `simcase`: **Studio가 CAD 문서 버전 14의 온도 표와 연성을 편집합니다.** `setMaterialProperty`는 전기 전도도, 영률, 열팽창을 표 `{kelvin, values}`로 정하고 다시 수로 되돌리며, `materialTable`은 속성의 표를 읽습니다. `addStudy`와 `editStudy`는 `joule`이나 `thermo_structural` 스터디의 `coupling`을 받아, 기본값인 필드 없이 순서대로 씁니다. 종류를 바꾸면 새 종류가 받는 coupling 필드를 남깁니다. 길이 단위를 바꿔도 표와 연성은 바뀌지 않습니다.
