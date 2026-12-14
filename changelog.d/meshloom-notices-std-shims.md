# Fixed

## English

- meshloom: the compiled extension's third-party notices now also list the standard library's own crates that rustc links beside std: `rustc-std-workspace-core` and `rustc-std-workspace-alloc` (the shims that re-export core and alloc to the standard library's vendored crates, on every platform) and std's `windows-link` (Windows), each under the standard library's MIT OR Apache-2.0 license. `tools/build_meshloom_notices.py` lists them, and the CAD worker's notices generator now reuses the same list.

## 한국어

- meshloom: 컴파일된 확장의 제3자 고지에 rustc가 std와 함께 링크하는 표준 라이브러리 자체 크레이트도 이제 나옵니다. 모든 플랫폼의 `rustc-std-workspace-core`·`rustc-std-workspace-alloc`(core와 alloc을 표준 라이브러리의 vendor 크레이트에 다시 내보내는 shim)과 Windows의 std `windows-link`이며, 모두 표준 라이브러리의 MIT OR Apache-2.0 라이선스입니다. `tools/build_meshloom_notices.py`가 이들을 나열하고, CAD 작업기 고지 생성기도 같은 목록을 씁니다.
