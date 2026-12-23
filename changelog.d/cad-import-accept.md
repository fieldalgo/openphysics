# Added

## English

- CAD import: **a closed solid that fails only the kernel's check tests an import may accept can be imported with `"accept": "kernel_check"` (CAD document version 16 section 4.9).** The STEP and IGES listings give every solid `acceptable`: for a closed solid the import refuses `invalid` whose failed tests are all in the section's list (matched by class, number and name) and whose kernel volume and display-mesh volume (chord 0.01 mm) differ by at most the mesh's area times 0.01 mm, the tests with their counts, the two volumes and that bound; `null` for any other solid. An import with the key reads such a solid as it is, and the replay's reply gives the body `accepted` (its tests); without the key the solid is refused `invalid` as before. Any other value of the key is refused with `CAD_SCHEMA` at `/commands/<i>/accept`. On a solid that passes, or one that also fails another test, the key changes nothing.

## 한국어

- CAD 가져오기: **커널 검사에서 가져오기가 받아들일 수 있는 시험만 통과하지 못하는 닫힌 솔리드를 `"accept": "kernel_check"`로 가져올 수 있습니다(CAD 문서 버전 16 4.9절).** STEP과 IGES 목록은 모든 솔리드에 `acceptable`을 줍니다. 가져오기가 `invalid`로 거부하는 닫힌 솔리드 중 통과하지 못한 시험이 모두 그 절의 목록에 있고(클래스, 번호, 이름으로 맞춤) 커널 부피와 표시 메시(현 0.01 mm) 부피의 차가 메시 넓이 곱하기 0.01 mm 이하인 솔리드에는 시험과 그 횟수, 두 부피와 그 한계를, 다른 솔리드에는 `null`을 줍니다. 이 키가 있는 가져오기는 그런 솔리드를 읽힌 그대로 읽고, 재생 응답은 그 바디에 `accepted`(그 시험들)를 줍니다. 키가 없으면 그 솔리드는 전처럼 `invalid`로 거부됩니다. 키의 다른 값은 `/commands/<i>/accept`에서 `CAD_SCHEMA`로 거부합니다. 통과하는 솔리드나 다른 시험도 통과하지 못하는 솔리드에서는 키가 아무것도 바꾸지 않습니다.
