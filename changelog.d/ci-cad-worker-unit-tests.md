# Changed

## English

- CI: **the CAD worker's Rust unit tests run where the worker is built**: in `validate.yml`'s `cad-worker` job when the worker is rebuilt (the cache key covers the same sources), and in `CAD on macOS and Windows` after its build.

## 한국어

- CI: **CAD 작업기의 Rust 단위 시험을 작업기를 빌드하는 곳에서 돌립니다.** `validate.yml`의 `cad-worker` 작업에서는 작업기를 다시 빌드할 때(캐시 키가 같은 소스를 덮음), `CAD on macOS and Windows`에서는 빌드 뒤에 돌립니다.
