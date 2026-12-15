# Added

## English

- `simcase`: **the measured inventory behind the CAD support page's supported-scale section.** `tests/simcase/data/cad_support_inventory.json` (schema `cad-support-inventory-1`) lists 133 error entries from 47 wired cases of stages 6a to 7b, one per checked quantity: study, model, closed-form reference, mesh size, tetrahedra, and the printed absolute error with its bound. It also lists each case's largest run (time and peak memory) and the limits of contract versions 12 and 13. `tests/simcase/data/cad_support_measurements.json` holds the measurement it cites: every wired case of the physics corpora run through its own runner, one process per case, on `f7f4455e0` (Linux, 4 cores). Only errors a runner prints are used; cases whose runner asserts without printing (stages 3 to 5) are not in it. No case or expectation changed.

## 한국어

- `simcase`: **CAD 지원 페이지의 지원 규모 절의 바탕이 되는 측정 목록.** `tests/simcase/data/cad_support_inventory.json`(스키마 `cad-support-inventory-1`)은 6a–7b단계 wired 사례 47건에서 확인 양마다 하나씩 오차 항목 133개를 담습니다. 각 항목은 스터디, 모델, 닫힌 꼴 기준, 메시 크기, 사면체 수, 출력된 절대 오차와 그 한도를 가집니다. 사례마다 가장 큰 실행(시간, 최대 메모리)과 계약 버전 12·13의 한도도 담습니다. 이 파일이 인용하는 측정은 `tests/simcase/data/cad_support_measurements.json`에 있습니다: 물리 코퍼스의 wired 사례를 각자의 러너로 사례마다 한 프로세스씩 `f7f4455e0`(Linux, 4코어)에서 실행한 결과입니다. 러너가 출력한 오차만 썼고, 출력 없이 단언만 하는 러너의 사례(3–5단계)는 들어 있지 않습니다. 사례와 기대값은 바뀌지 않았습니다.
