# Changed

## English

- CAD worker: **an enclosure that `subtract` leaves with no region is refused `CAD_ENCLOSURE` `empty`** (contract version 16 section 6.1), with the bodies of `around`, asking for a margin above 0; it was refused `kernel`. A box with margin 0 around a box gives it.

## 한국어

- CAD 작업기: **`subtract` 뒤에 영역이 남지 않는 enclosure를 `CAD_ENCLOSURE` `empty`로 거부합니다**(계약 버전 16 6.1절). `around`의 바디를 주고 0보다 큰 여유를 요청합니다. 전에는 `kernel`로 거부했습니다. 상자 둘레의 여유 0 상자가 그렇습니다.
