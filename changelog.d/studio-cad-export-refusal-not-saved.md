# Fixed

## English

- Studio: **a refused export is worded instead of saved as the file.** The server answers an export refusal (meshio not installed, no field maps, a name it cannot write, a wrong time index) with HTTP 200 and JSON, as the other CAD routes do. The export menu treated any HTTP 200 answer as the file: it saved the refusal under the export's file name and said "Saved". It now shows the refusal's words beside the buttons and saves nothing.

## 한국어

- Studio: **거절된 내보내기를 파일로 저장하지 않고 문장으로 알립니다.** 서버는 다른 CAD 경로처럼 내보내기 거절(meshio 미설치, 장 지도 없음, 쓸 수 없는 이름, 잘못된 시각 색인)을 HTTP 200과 JSON으로 답합니다. 내보내기 메뉴는 HTTP 200 응답을 모두 파일로 여겨, 거절 응답을 내보내기 파일 이름으로 저장하고 "저장함"이라고 했습니다. 이제 버튼 옆에 거절 문장을 보이고 아무것도 저장하지 않습니다.
