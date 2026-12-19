# Fixed

## English

- `simcase`: **3D summaries no longer fail on a complex material value.** The reader holds `relative_permittivity` complex (`3.3` reads as `3.3+0j`), also when the run does not read it. The `materials` of every 3D kind's summary (steady and transient heat, Joule heating, mechanics, acoustics) now writes such a value as a complex value object. Before, writing the summary raised `TypeError`. Real values and table records are written as before.

## 한국어

- `simcase`: **3D 요약이 복소수 재료 값에서 실패하지 않습니다.** 리더는 `relative_permittivity`를 복소수로 담습니다(`3.3`은 `3.3+0j`). 실행이 그 값을 읽지 않을 때도 그렇습니다. 이제 모든 3D 종류(정상·과도 열, 줄 가열, 역학, 음향) 요약의 `materials`는 그런 값을 복소수 값 객체로 씁니다. 전에는 요약을 쓸 때 `TypeError`가 났습니다. 실수 값과 표 기록은 전과 같이 씁니다.
