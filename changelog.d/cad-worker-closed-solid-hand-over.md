# Added

## English

- CAD worker: **a closed solid that fails only the kernel's gap and tolerance tests, and whose largest gap the kernel certifies, is handed to a `repair` that follows its import** (contract version 16 section 4.4). The tests are SmBrep's 0 to 3, 5, 6, 59 and 82, matched by class and number. The listing gives such a solid `"hand_over": "tolerance"`, `checks` (the failing tests' names) and `hand_over_gap_mm` (the largest gap, rounded up to the next 1e-6 mm). A `repair` whose result still fails the kernel's check is refused with the import's own `invalid`, the same reply as without the repair. Without a `repair` nothing changes. A listing judges this only while it has three times the time it has already taken left, so that a large file is still listed within the limit; the import cache keeps the judgments and the time the read took, so that a later listing of the file gives the same answer. NIST FTC-11 is the file this is for.

## 한국어

- CAD 작업기: **커널의 틈·허용오차 시험만 실패하고 가장 큰 틈을 커널이 확인해 주는 닫힌 솔리드를, 가져오기 뒤에 오는 `repair`에 넘깁니다**(계약 버전 16 4.4절). 대상 시험은 SmBrep의 0~3, 5, 6, 59, 82이며 부류와 번호로 맞춥니다. 목록은 이런 솔리드에 `"hand_over": "tolerance"`, 실패한 시험 이름인 `checks`, 가장 큰 틈을 1e-6 mm 단위로 올린 `hand_over_gap_mm`을 줍니다. 결과가 여전히 커널 검사에 실패하는 `repair`는 가져오기 자신의 `invalid`로 거부하며, `repair`가 없을 때와 같은 답입니다. `repair`가 없으면 아무것도 바뀌지 않습니다. 목록은 남은 시간이 그때까지 쓴 시간의 세 배 이상일 때만 이를 판정하므로, 큰 파일도 한도 안에서 목록이 나옵니다. 가져오기 캐시가 판정과 읽기에 걸린 시간을 간직하므로 같은 파일의 나중 목록도 같은 답을 줍니다. NIST FTC-11을 위한 것입니다.
