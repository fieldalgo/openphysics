# Changed

## English

- `simcase` Studio CAD: **a second-order steady heat run iterates with AMG where PyAMG is installed**, as a second-order structure does; without PyAMG it keeps the diagonal, with the same path and bits as before. A thermo-structural study's own second-order heat takes the same preconditioner. **Its temperatures can differ in the last digits**: within 1e-12 of the temperature rise on the parts measured, not to the bit. The record's `solver` and the `CAD_HEAT` `unsolved` refusal name the preconditioner used; Studio words it as *AMG preconditioner* or *diagonal preconditioner*. On NIST STC-07 at D/20 the heat solve takes 166 s instead of 398 s, and on CTC-03 it converges at 943 MB instead of factoring at 1,952 MB. NIST FTC-07 at D/20 is solved by neither: refused as unsolved after 544 s with the diagonal, it ends as `CAD_HEAT_TIMEOUT` with AMG. [CAD document version 16 section 28](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **2차 정상 열 실행은 PyAMG가 설치된 곳에서 AMG로 반복합니다.** 2차 구조와 같습니다. PyAMG가 없으면 대각을 그대로 쓰며 길과 비트도 전과 같습니다. 열-구조 연구의 2차 자체 열도 같은 전처리기를 씁니다. **온도는 마지막 자릿수에서 다를 수 있습니다.** 잰 부품에서는 비트까지가 아니라 온도 상승의 1e-12 이내였습니다. 기록의 `solver`와 `CAD_HEAT` `unsolved` 거부는 쓴 전처리기를 밝히며, Studio는 *AMG 전처리* 또는 *대각 전처리*로 씁니다. D/20의 NIST STC-07에서 열 풀이는 398초 대신 166초 걸리고, CTC-03은 1,952 MB로 인수분해하는 대신 943 MB로 수렴합니다. D/20의 NIST FTC-07은 어느 쪽도 풀지 못합니다. 대각으로는 544초 뒤 unsolved로 거부되고, AMG로는 `CAD_HEAT_TIMEOUT`으로 끝납니다. [CAD 문서 버전 16 28절](packages/simcase/cad_document_v16.md).
