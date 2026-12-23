# Fixed

## English

- `simcase`: **a run whose mesh leaves a very small face without a triangle is shown, not refused as "Invalid heat result."** The server's record names such a face with 0 W (NIST FTC-11 AP242 e2, face 1227) while its field and surface leave it out; the page now reads it when that face's heat rate, or current, is exactly 0 at every time, in steady heat, transient heat, electric, Joule and structural records, and refuses any other difference as before. [Workspace guide](docs/packages/simcase/workspace.md), [version 16 section 11](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **메시가 아주 작은 면에 삼각형을 주지 않은 실행이 "열해석 결과를 확인할 수 없습니다."로 거부되지 않고 보입니다.** 서버 기록은 그런 면을 0 W로 적고(NIST FTC-11 AP242 e2의 면 1227) 필드와 표면에서는 뺍니다. 이제 페이지는 정상 열, 과도 열, 전기, 줄 발열, 구조 기록에서 그 면의 열유량이나 전류가 모든 시각에 정확히 0일 때 기록을 읽고, 그 밖의 어긋남은 전처럼 거부합니다. [작업 공간 안내](packages/simcase/workspace.md), [버전 16 11절](packages/simcase/cad_document_v16.md).
