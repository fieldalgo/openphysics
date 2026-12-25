# Changed

## English

- simcase: **a second-order steady heat run with AMG is estimated at its own 0.75 s per 1000 tetrahedra**: where PyAMG loads, the estimate no longer uses the slope fitted without it. Five parts measured after the choice took 0.34 to 0.47 of the new line, and no mesh under the element limit reaches the time warning.

## 한국어

- simcase: **AMG를 쓰는 2차 정상 열 실행의 예상 시간이 따로 사면체 1000개마다 0.75 s입니다**. PyAMG가 올라오면 PyAMG 없이 맞춘 기울기를 더는 쓰지 않습니다. 고른 뒤에 잰 부품 다섯 개는 새 선의 0.34~0.47이 걸렸고, 요소 한도 아래의 어떤 메시도 시간 경고에 닿지 않습니다.
