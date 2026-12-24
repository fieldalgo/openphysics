# Added

## English

- Studio: the 2D physics page runs `flow.richards2d` documents (variably saturated flow, the Richards equation), transient or steady, in the rectangle or the region form. Each soil row edits the law's parameters with the reader's units and draws θ(h) and K(h) from the engine's closed forms (with the air-entry factor when `air_entry_head` is set); each boundary name has a row with its one condition, a time table shown read-only; the study row has the resolution check box. It shows, at every time on the slider:
  - the pressure head, the water content, the degree of saturation and the Darcy velocity;
  - per boundary name the cumulative inflow and the step's flow rate, with the kind's "front resolution not judged" words in the same row;
  - the stored water, one water-balance line with the summary's residuals, the seepage and the resolution check's result;
  - the cumulative inflow and the stored water against time.

  **Export VTU** and **Export CSV** write the run's arrays at full precision (the pressure head, the water content, the degree of saturation, the seepage face's active nodes and the Darcy velocity per triangle, with their units) at every instant, also those whose fields the record does not keep. Warnings and refusals are shown at their rows in the kind's words; an `accept` reason is written only when one is given. Bounds before the solve: 50,000 triangles (the refined mesh too, with the resolution check) and the 8 MB record; the estimate counts the check's second solve, and a run over 30 s asks first. A document with the kind's atmospheric boundaries or water levels (`atmospheric_boundary`, `water_level_elevation`) is refused at the type row before meshing: these conditions run from the command line and Python, and the page does not show them yet. No soil is named on the page.

## 한국어

- Studio: 2D 물리 화면이 `flow.richards2d` 문서(변포화 유동, Richards 방정식)를 과도나 정상으로, 직사각형이나 영역 형식으로 실행합니다. 흙 행마다 법칙의 매개변수를 읽는 쪽의 단위로 고치고 θ(h)와 K(h)를 엔진의 닫힌 식으로 그립니다(`air_entry_head`가 있으면 공기 유입 배수와 함께). 경계 이름마다 그 하나의 조건과 함께 행이 있고 시간표는 읽기 전용으로 보이며, 해석 행에 해상도 점검 상자가 있습니다. 슬라이더의 시각마다 다음을 보입니다:
  - 압력 수두, 함수율, 포화도, 다르시 속도;
  - 경계 이름마다 누적 유입과 걸음의 유량, 같은 행에 종류의 "front resolution not judged" 말;
  - 저류수, 요약의 잔차를 쓴 물 수지 한 줄, 침출, 해상도 점검의 결과;
  - 시간에 따른 누적 유입과 저류수.

  **Export VTU**와 **Export CSV**는 실행의 배열(압력 수두, 함수율, 포화도, 침출면의 활성 절점, 삼각형마다의 다르시 속도와 그 단위)을 모든 순간에서, 기록이 장을 남기지 않은 순간도 포함해 전체 정밀도로 씁니다. 경고와 거부는 그 행에서 종류의 말로 보이며, `accept` 까닭은 줄 때만 씁니다. 풀기 전의 한계는 삼각형 50,000개(해상도 점검이 있으면 세분한 메시도)와 8 MB 기록입니다. 추정은 점검의 두 번째 풀이를 넣어 세고, 30초를 넘는 실행은 먼저 묻습니다. 종류의 대기 경계나 수위(`atmospheric_boundary`, `water_level_elevation`)가 있는 문서는 메시를 만들기 전에 유형 행에서 거부합니다. 이 조건은 명령줄과 Python에서 실행되며, 이 화면은 아직 보이지 않습니다. 이 화면은 흙의 이름을 들지 않습니다.
