# Changed

## English

- CAD worker: **a listing's `repairable_at_mm` is rounded up to the next micrometre** (never below the estimate), so the value read off the screen and typed into a `repair` sews every pair it was estimated from: a lid lifted 0.01 mm listed 0.009999999999999787, at which the kernel sewed nothing, and now lists 0.01; a lid tilted 0.02 to 0.05 mm lists 0.050001.

## 한국어

- CAD 작업기: **목록의 `repairable_at_mm`을 다음 마이크로미터로 올립니다**(추정값보다 작지 않게). 화면의 값을 그대로 `repair`에 넣으면 추정에 쓴 짝을 모두 꿰맵니다. 0.01 mm 들린 뚜껑은 커널이 아무것도 꿰매지 못하던 0.009999999999999787 대신 0.01로, 0.02–0.05 mm 기운 뚜껑은 0.050001로 나옵니다.
