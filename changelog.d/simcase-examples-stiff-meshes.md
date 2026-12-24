# Changed

## English

- `simcase`: **the shipped 3D structural examples are no longer 17 to 91 % too stiff in bending.** Linear tetrahedra lock in bending, and a user copies an example's mesh. On ten-node tetrahedra the first frequency of `response_spectrum_cantilever` is 41.0 instead of 50.4 Hz (beam theory 40.9), that of `random_vibration_cantilever` 686 instead of 762 Hz (685), and the first load factor of `buckling_column` 4.108 instead of 4.93 (4.087). `topology_cantilever3d`, which takes linear tetrahedra only, is on 0.1 m with at most 60 updates and still 8 to 10 % too stiff; its page says so.

## 한국어

- `simcase`: **함께 싣는 3D 구조 예제가 굽힘에서 17–91 % 너무 뻣뻣하지 않게 했습니다.** 선형 사면체는 굽힘에서 잠기고, 사용자는 예제의 메시를 베껴 씁니다. 10절점 사면체에서 `response_spectrum_cantilever`의 첫 진동수는 50.4 대신 41.0 Hz(보 이론 40.9), `random_vibration_cantilever`는 762 대신 686 Hz(685), `buckling_column`의 첫 하중 배수는 4.93 대신 4.108(4.087)입니다. 선형 사면체만 받는 `topology_cantilever3d`는 0.1 m와 갱신 최대 60번이며 여전히 8–10 % 너무 뻣뻣하고, 그 문서에 적었습니다.
