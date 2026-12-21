# Fixed

## English

- simcase: **`maximum_displacement` of the 3D elasticity, thermoelastic, piezoelectric and nonlinear results, and the one in Studio's stress run record, is now the largest value of the same nodal |u| that picks `maximum_displacement_node`.** It was the norm of that node's displacement computed again, which on Windows could differ from the documented "largest nodal |u|" in the last bit (on the thermoelastic via card it reported 6.019137685707822e-11 m where the largest nodal |u| is 6.019137685707824e-11 m). The node and the position are unchanged.

## 한국어

- simcase: **3D 탄성·열탄성·압전·비선형 결과와 Studio 응력 실행 기록의 `maximum_displacement`가 이제 `maximum_displacement_node`를 고르는 바로 그 절점 |u| 값들의 최댓값입니다.** 전에는 그 절점의 변위 크기를 따로 다시 계산했고, Windows에서는 문서의 «절점 |u|의 최댓값»과 마지막 비트가 다를 수 있었습니다(열탄성 비아 카드에서 절점 |u|의 최댓값은 6.019137685707824e-11 m인데 6.019137685707822e-11 m를 보고함). 절점과 위치는 그대로입니다.
