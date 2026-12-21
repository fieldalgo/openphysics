# Fixed

## English

- Studio: **the main 3D view no longer goes blank after many clicks with results maps open.** Each structural, study, other-mesh and comparison map made a new WebGL context every time the panel was drawn again, on each face click or language change. After about sixteen, the browser dropped the oldest context, the main 3D view's, and the model disappeared. Each map now keeps one viewer per run and reuses it, and releases it when the map is cleared.

## 한국어

- Studio: **결과 지도를 연 채 여러 번 눌러도 주 3D 보기가 비지 않습니다.** 구조·스터디·다른 메시·비교 지도는 면을 누르거나 언어를 바꿔 패널을 다시 그릴 때마다 WebGL 컨텍스트를 새로 만들었습니다. 열여섯 개쯤이 되면 브라우저가 가장 오래된 컨텍스트, 곧 주 3D 보기의 컨텍스트를 버려 모델이 사라졌습니다. 이제 지도마다 실행 하나에 보기 하나를 두고 다시 쓰며, 지도를 지우면 놓아 줍니다.
