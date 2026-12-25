# Changed

## English

- `simcase` Studio CAD: **a coupled thermoelastic run factors its structure once wherever the factorization fits the memory limit**, even where the iteration would converge, and keeps it for every solve of the loop. **The answers of such runs can differ from before within the iteration's tolerance** (at most 1.1e-13 of the largest value of temperature, displacement or stress on the runs measured), **and they use more memory** (a 100 mm cube at D/60: 2,464 MB instead of 1,253 MB). A 100 mm steel cube at D/60 takes 98 s instead of 837 s. Runs that factor today, a table of E, a factorization that does not fit, a study solved once, the memory estimate, the refusals and the time limit are unchanged. [CAD document version 16 section 25](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **연성 열탄성 실행은 인수분해가 메모리 한도에 들면 구조를 한 번 인수분해합니다.** 반복이 수렴하는 곳에서도 그렇게 하며, 반복의 모든 풀이에 그것을 간직합니다. **이런 실행의 답은 반복의 허용오차 안에서 전과 다를 수 있고**(잰 실행에서 온도, 변위, 응력의 가장 큰 값의 1.1e-13 이내), **메모리를 더 씁니다**(D/60의 100 mm 정육면체: 1,253 MB 대신 2,464 MB). D/60의 100 mm 강철 정육면체는 837초 대신 98초 걸립니다. 오늘 인수분해하는 실행, E 표, 들지 않는 인수분해, 한 번 푸는 연구, 메모리 추정, 거부, 시간 한도는 바뀌지 않습니다. [CAD 문서 버전 16 25절](packages/simcase/cad_document_v16.md).
