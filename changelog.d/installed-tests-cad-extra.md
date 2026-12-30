# Fixed

## English

- The installed tests install every extra of the wheels again: they leave out
  only `openphysics[cad]`, which requires the CAD worker the run does not
  build, say so in the log, and a tool test fails if any other extra would be
  left out. The release's full install checks `openphysics[cad]`.

## 한국어

- 설치 시험이 다시 wheel의 모든 extra를 설치합니다. 그 실행이 빌드하지 않는 CAD
  작업기를 요구하는 `openphysics[cad]`만 빼고 로그에 그렇게 적으며, 다른 extra가
  빠지면 도구 시험이 실패합니다. `openphysics[cad]`는 릴리스의 전체 설치가 확인합니다.
