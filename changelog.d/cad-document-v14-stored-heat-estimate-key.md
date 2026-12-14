# Changed

## English

- `simcase`: **CAD document version 14 fixes the stored heat of a thermo-elastic run with tables and the estimate key of a thermo-elastic study.** When the capacity at constant strain changes between intervals, `stored_j` accumulates each interval's stored heat with that interval's capacity, so the heat balance stays exact. A study with coupled thermo-elasticity over a transient heat study iterates even without a table, and its estimate carries `coupling`.

## 한국어

- `simcase`: **CAD 문서 버전 14가 표가 있는 열탄성 실행의 저장 열과 열탄성 스터디의 추정 키를 정합니다.** 일정 변형률 열용량이 구간마다 바뀌면 `stored_j`는 구간마다의 저장 열을 그 구간의 열용량으로 쌓으므로 열 균형이 정확히 남습니다. 과도 열 스터디 위의 연성 열탄성 스터디는 표가 없어도 반복하므로, 그 추정에 `coupling`이 있습니다.
