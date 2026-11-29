# Added

## English

- `simcase` Studio: **3D transient heat in the 3D model (T1).**
  - Study 1 can be **Time dependent**: the model then writes one `thermal.transient3d` document.
  - You set the heat capacity per material, the initial temperature, the times (a range or a list, at most 200) and one heat source window. The page refuses in the run's own words.
  - Results show a time slider over the exact study times, with the surface, cut and probe at that time. They also show graphs of T max(t) and of the heat rate per boundary, and a probe over time with its CSV.
  - The values table's energy balance line reads the residual over the run's largest gross heat rate, which it shows.
  - Compare pairs runs of one kind.

  Checks TH9, TH10, PX5 and PX6 are in the docs. [3D view, time dependent](docs/packages/simcase/studio_3d.md#time-dependent).

## 한국어

- `simcase` Studio: **3D 모델의 3D 과도 열(T1).**
  - Study 1을 **Time dependent**로 둘 수 있고, 그러면 모델은 `thermal.transient3d` 문서 하나를 씁니다.
  - 재료마다 열용량, 초기 온도, 시각(범위나 목록, 많아야 200개), 열원 창 하나를 정하며, 화면은 실행과 같은 문구로 거부합니다.
  - 결과는 정확한 연구 시각 위의 시간 슬라이더와 그 시각의 겉면, 단면, 탐침을 보여 줍니다. T max(t)와 경계별 열률 그래프, CSV가 있는 시간에 따른 탐침도 보여 줍니다.
  - 값 표의 에너지 균형 줄은 실행의 가장 큰 총 열률을 보여 주며 그에 대한 잔차를 읽습니다.
  - Compare는 같은 종류의 실행끼리 짝짓습니다.

  확인 TH9, TH10, PX5, PX6은 문서에 있습니다. [3D 보기, 시간 의존](packages/simcase/studio_3d.md#시간-의존).
