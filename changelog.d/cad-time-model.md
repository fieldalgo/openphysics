# Added

## English

- Studio CAD: the **time model of a run** (CAD document version 12, draft): `cad_limits.time_s` gives the expected wall time as 2.2 s plus 0.169, 0.370, 0.281 or 0.282 s per 1,000 tetrahedra for steady heat, transient heat (10 steps), electric and structural solves, summed over the solves of a Joule or thermo-structural run, plus 0.001 s per 1,000 tetrahedra and step beyond 10. It is an estimate only; nothing is refused for it. The 78 measured runs are committed and every one is at or below its line.

## 한국어

- Studio CAD: **실행 시간 모형** 추가(CAD 문서 버전 12 초안). `cad_limits.time_s`는 예상 벽시계 시간을 2.2 s에 사면체 1,000개당 정상 열 0.169, 과도 열(10걸음) 0.370, 전기 0.281, 구조 0.282 s를 더하고, Joule·열-구조 실행은 풀이별 값을 합하며, 10걸음을 넘는 걸음마다 사면체 1,000개당 0.001 s를 더한 값으로 줍니다. 추정값일 뿐 이것으로 거부하지 않습니다. 측정 실행 78개를 함께 커밋했고, 모두 모형 이하입니다.
