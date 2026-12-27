# Fixed

## English

- tools: the check of a release's installed wheels no longer stops with an `AttributeError`. It asked for the refusal without `meshloom` with a stand-in that lacks what the refusal now reads; it now validates and runs a shipped 3D example, as a user would.

## 한국어

- tools: 배포한 휠을 설치해 보는 검사가 더는 `AttributeError`로 멈추지 않습니다. `meshloom`이 없을 때의 거절을 임시 객체로 확인했는데, 거절 문구가 지금 읽는 속성이 그 객체에 없었습니다. 이제 사용자가 하듯 3D 예제를 검사하고 실행해 확인합니다.
