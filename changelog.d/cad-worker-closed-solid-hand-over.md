# Added

## English

- CAD worker: **a closed solid that the import's own repair leaves failing only the kernel's tolerance tests is handed to a `repair` that follows its import** (contract version 16 section 4.4). The tests are SmBrep's 5, 6, 59 and 82, matched by class and number. The listing gives such a solid `"hand_over": "tolerance"` and `checks`, the failing tests' names. A `repair` whose result still fails the kernel's check is refused with the import's own `invalid`, the same reply as without the repair. Without a `repair` nothing changes. NIST FTC-11 is the file this is for.

## 한국어

- CAD 작업기: **가져오기 자체의 수리 뒤에도 커널의 허용오차 시험만 실패하는 닫힌 솔리드를, 가져오기 뒤에 오는 `repair`에 넘깁니다**(계약 버전 16 4.4절). 대상 시험은 SmBrep의 5, 6, 59, 82이며 부류와 번호로 맞춥니다. 목록은 이런 솔리드에 `"hand_over": "tolerance"`와 실패한 시험 이름인 `checks`를 줍니다. 결과가 여전히 커널 검사에 실패하는 `repair`는 가져오기 자신의 `invalid`로 거부하며, `repair`가 없을 때와 같은 답입니다. `repair`가 없으면 아무것도 바뀌지 않습니다. NIST FTC-11을 위한 것입니다.
