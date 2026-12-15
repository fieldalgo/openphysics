# Added

## English

- `simcase`: **the measured inventory behind the CAD support page's supported-scale section.** `tests/simcase/data/cad_support_inventory.json` (schema `cad-support-inventory-1`) lists 92 wired accuracy cases of stages 3 to 7b. For the 47 cases whose runner prints its error there is one entry per checked quantity, with the absolute error and its bound at each mesh size. The other 45 runners assert their closed form or reference without printing the error, so those cases give their mesh sizes only and read "error not printed". The file also lists each case's largest run (time and peak memory) and the limits of contract versions 12 and 13. Stage 3-4 and stage 5 case ids carry `S4-` and `S5-`, because their names repeat across corpora. `tests/simcase/data/cad_support_measurements.json` holds the measurement it cites: every wired case of the physics corpora run through its own runner, one process per case, on `f7f4455e0` (Linux, 4 cores). No case or expectation changed.

## 한국어

- `simcase`: **CAD 지원 페이지의 지원 규모 절의 바탕이 되는 측정 목록.** `tests/simcase/data/cad_support_inventory.json`(스키마 `cad-support-inventory-1`)은 3–7b단계 wired 정확도 사례 92건을 담습니다. 러너가 오차를 출력하는 47건은 확인 양마다 항목 하나로, 메시 크기마다 절대 오차와 그 한도를 가집니다. 나머지 45건의 러너는 오차를 출력하지 않고 닫힌 꼴이나 기준만 단언하므로, 메시 크기만 담기고 "오차 출력 안 됨"으로 읽힙니다. 사례마다 가장 큰 실행(시간, 최대 메모리)과 계약 버전 12·13의 한도도 담습니다. 3–4단계와 5단계 사례 이름이 코퍼스마다 겹쳐서 그 id에는 `S4-`, `S5-`를 붙였습니다. 이 파일이 인용하는 측정은 `tests/simcase/data/cad_support_measurements.json`에 있습니다: 물리 코퍼스의 wired 사례를 각자의 러너로 사례마다 한 프로세스씩 `f7f4455e0`(Linux, 4코어)에서 실행한 결과입니다. 사례와 기대값은 바뀌지 않았습니다.
