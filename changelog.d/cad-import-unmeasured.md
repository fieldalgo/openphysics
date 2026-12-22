# Fixed

## English

- CAD worker and Studio: **an imported solid too large or too small to measure is refused as the import**, with `CAD_IMPORT` `reason` `unmeasured`. A 2 km box was refused with `CAD_EXTRUDE`, which Studio words as an extrusion that cannot be built. The sentence now points at the file's unit. Boxes from 0.0001 mm to 1 km import to their exact volumes.

## 한국어

- CAD 작업기와 Studio: **너무 크거나 작아 잴 수 없는 솔리드는 가져오기로 거부합니다.** `CAD_IMPORT` `reason` `unmeasured`입니다. 2 km 상자가 `CAD_EXTRUDE`로 거부되어 Studio가 돌출 형상을 만들 수 없다고 말했습니다. 이제 파일의 단위를 확인하라고 알려 줍니다. 0.0001 mm에서 1 km까지의 상자는 정확한 부피로 들어옵니다.
