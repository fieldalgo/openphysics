# Added

## English

- CAD worker: **a STEP listing marks a solid it had no time to judge with `"judged": false`** (CAD document version 16 sections 4.4 and 4.9). Before, `acceptable: null` meant either "judged, not acceptable" or "not judged", so Studio could not offer accept for a solid left unjudged. The key is absent on every other solid. A listing that gives it is never kept in the import cache.

## 한국어

- CAD 작업기: **STEP 목록이 판정할 시간이 없던 솔리드에 `"judged": false`를 적습니다**(CAD 문서 버전 16 4.4절, 4.9절). 전에는 `acceptable: null`이 "판정했고 받아들일 수 없음"과 "판정하지 않음"을 함께 뜻해서, Studio가 판정하지 못한 솔리드에 받아들이기를 권할 수 없었습니다. 다른 솔리드에는 그 키가 없습니다. 이 키를 주는 목록은 가져오기 캐시에 간직되지 않습니다.
