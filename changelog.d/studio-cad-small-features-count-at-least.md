# Fixed

## English

- `simcase`: **a count stopped at the element limit no longer reads as an estimate in the small-features hint.** Where small features set the count, the hint said "with them about N" even when the count had stopped once it passed the limit, so N was only a lower bound. It now says "with them at least N" for a stopped count, and "about N" as before for a whole one. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **요소 한도에서 멈춘 셈을 작은 형상 안내가 추정처럼 적지 않습니다.** 작은 형상이 셈을 정할 때, 셈이 한도를 넘어 멈춰 N이 아래 한계일 뿐인데도 안내가 "그것들 때문에 약 N개"라고 적었습니다. 이제 멈춘 셈에는 "그것들 때문에 적어도 N개", 끝까지 센 셈에는 전처럼 "약 N개"라고 적습니다. [작업 공간 안내](packages/simcase/workspace.md).
