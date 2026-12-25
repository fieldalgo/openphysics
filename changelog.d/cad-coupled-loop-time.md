# Changed

## English

- `simcase` Studio CAD: **the expected time of a coupled thermoelastic run follows the factorization it keeps.** On one mesh at first order, without temperature tables of Young's modulus or the expansion and without Joule heat, it is the time of the study solved once plus every solve of the loop, at 1.2 times the count, and grows with the time steps. NIST CTC-05 at D/12, which takes about 110 s, is foreseen at 360 s instead of 1,938 s. Memory, refusals and results do not change. [CAD document version 16 section 21.2](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **연성 열탄성 실행의 예상 시간이 간직한 인수분해를 따릅니다.** 메시 하나의 1차 요소이고 영률과 열팽창 계수에 온도 표가 없으며 Joule 발열이 없으면, 한 번 푸는 시간에 반복의 모든 풀이를 더한 시간을 센 수의 1.2배에서 세며, 시간 단계가 많을수록 늘어납니다. 약 110초 걸리는 NIST CTC-05의 D/12는 1,938초 대신 360초로 예상합니다. 메모리, 거부, 결과는 바뀌지 않습니다. [CAD 문서 버전 16 21.2절](packages/simcase/cad_document_v16.md).
