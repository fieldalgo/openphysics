# Added

## English

- simcase: **A CAD material may give a yield strength.** In a version 17 document a material may have `yield_strength`, a number in Pa above 0 and at most 10¹⁰, after `thermal_expansion`. Studio, the CAD worker and the Python replay read and write it; Studio's material editing sets and clears it; a sweep does not vary it, and a temperature table or an earlier document version is refused. Only the coming linear buckling study reads it: every other study gives the same record with or without it. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md#176-the-stress-at-a-factor-and-the-yield-strength).

## 한국어

- simcase: **CAD 재료에 항복 강도를 줄 수 있습니다.** 버전 17 문서에서 재료는 `thermal_expansion` 뒤에 `yield_strength`를 가질 수 있으며, 0 초과 10¹⁰ 이하의 Pa 단위 수입니다. Studio, CAD 작업기, 파이썬 재생이 이를 읽고 쓰며, Studio의 재료 편집이 이를 정하고 지웁니다. 훑기는 이를 바꾸지 않으며, 온도 표나 이전 문서 버전에서는 거부됩니다. 이를 읽는 것은 앞으로 들어올 선형 좌굴 해석뿐이며, 다른 해석은 이것이 있든 없든 같은 기록을 냅니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md#176-계수에서의-응력과-항복-강도)을 보십시오.
