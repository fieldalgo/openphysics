# Added

## English

- `simcase` Studio: **3D transient heat in the 3D model (T1).** Study 1 can be **Time dependent**: the model then writes one `thermal.transient3d` document. You set the heat capacity per material, the initial temperature, the times (a range or a list, at most 200) and one heat source window, and Studio's guards refuse in its own words before anything starts. `POST /api/model3d/run` takes these documents (`run_kinds` gains the row). Their solve runs in a spawn child that **Cancel run** ends. The record `thermal-transient3d-run-v1` keeps the engine summary as values and up to 12 surface frames. Results show a time slider over the exact study times with the surface, cut and probe at that time, graphs of T max(t) and the heat rate per boundary, and a probe over time with its CSV. A model with a time-dependent document or run is saved as model3d session version 2; steady models are saved as version 1, byte for byte as before. Checks TH1 to TH9 and PX1 and PX3 to PX6 are in the docs. [3D view, time dependent](docs/packages/simcase/studio_3d.md#time-dependent).

## 한국어

- `simcase` Studio: **3D 모델의 3D 과도 열(T1).** Study 1을 **Time dependent**로 둘 수 있고, 그러면 모델은 `thermal.transient3d` 문서 하나를 씁니다. 재료마다 열용량, 초기 온도, 시각(범위나 목록, 많아야 200개), 열원 창 하나를 정하며, Studio의 가드가 아무것도 시작하기 전에 자기 문구로 거부합니다. `POST /api/model3d/run`이 이 문서를 받습니다(`run_kinds`에 행이 늘어남). 풀이는 **Cancel run**이 끝내는 spawn 자식 프로세스에서 돕니다. 기록 `thermal-transient3d-run-v1`은 엔진 요약을 값으로, 겉면 프레임을 12개까지 보관합니다. 결과는 정확한 연구 시각 위의 시간 슬라이더와 그 시각의 겉면, 단면, 탐침, T max(t)와 경계별 열률 그래프, CSV가 있는 시간에 따른 탐침을 보여 줍니다. 시간 의존 문서나 실행이 있는 모델은 model3d 세션 버전 2로 저장하고, 정상 모델은 전처럼 바이트까지 같은 버전 1로 저장합니다. 확인 TH1~TH9, PX1, PX3~PX6은 문서에 있습니다. [3D 보기, 시간 의존](packages/simcase/studio_3d.md#시간-의존).
