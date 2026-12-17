# Added

## English

- `simcase.studio`: **a coupled joule loop that feeds the structure one way is reused whole (CAD stage 7d-2).** The loop of a `joule` study with a table of σ, under a `thermo_structural` study without thermo-elastic coupling, is kept as one unit under a key of what the loop reads.
  - **What is kept:** its last temperature, its values, its electric fields, its Joule heat moved onto the heat mesh, and its transfers' notes.
  - **When it is reused:** a run that edits only the structure reuses the loop.
  - **Equality:** the record equals the full recompute, byte for byte apart from `run` and `measured`.
  - **Not kept:** a loop that holds the structure, or is the run's last unit, is still `not_kept`.

  See [the CAD support page](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase.studio`: **구조를 한 방향으로 먹이는 결합 줄 루프를 통째로 재사용합니다(CAD 7d-2단계).** 열탄성 결합 없는 `thermo_structural` 연구 아래, σ 표가 있는 `joule` 연구의 루프를 한 단위로 보관합니다. 키는 루프가 읽는 것으로 만듭니다.
  - **보관하는 것:** 마지막 온도, 값, 전기 필드, 열 메시로 옮긴 줄 열, 전달 기록입니다.
  - **재사용하는 때:** 구조만 편집한 실행은 루프를 재사용합니다.
  - **동등성:** 기록은 `run`과 `measured`를 빼면 전체 재계산과 바이트까지 같습니다.
  - **보관하지 않는 것:** 구조를 품거나 실행의 마지막 단위인 루프는 여전히 `not_kept`입니다.

  [CAD 지원 범위](packages/simcase/cad_support.md)를 보세요.
