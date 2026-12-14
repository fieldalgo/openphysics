# Changed

## English

- `simcase` Studio CAD worker: **the worker's own code is compiled optimized.** `tools/studio_cad/build.py` compiled the worker's sources (`replay.rs` and its modules) with plain `rustc`, that is at opt-level 0; only SolidCraft's crates were optimized. It now passes `-C opt-level=2`, with `-C debug-assertions=on` and `-C overflow-checks=on` so that the worker keeps the checks it had at opt-level 0. Only its speed changes. The worker's `--plc` output is byte-identical over the 490 runs of the 195 corpus fixtures and for the external parts X1, X2 and X3 at h 2 to 20. On X3 (NIST CTC-05) the worker takes 6.6–8.6 s instead of 7.8–11.2 s on an idle 4-CPU Linux machine. Under a load average of 4 to 7 it takes 10.8–14.4 s instead of 12.4–18.7 s (the Studio worker limit for that document is 20.9 s). The corpus's 490 runs take 103.8 s instead of 116.3 s. The worker's own compile step takes 17 s instead of 6 s.

## 한국어

- `simcase` Studio CAD 작업기: **작업기 자체 코드를 최적화해 컴파일합니다.** `tools/studio_cad/build.py`는 작업기 소스(`replay.rs`와 그 모듈)를 그냥 `rustc`로, 즉 opt-level 0으로 컴파일했고, SolidCraft 크레이트만 최적화되어 있었습니다. 이제 `-C opt-level=2`를 주며, `-C debug-assertions=on`과 `-C overflow-checks=on`도 함께 주어 opt-level 0에서 하던 검사를 그대로 유지합니다. 바뀌는 것은 속도뿐입니다. 코퍼스 픽스처 195개의 실행 490개와 외부 부품 X1·X2·X3(h 2–20)에서 작업기의 `--plc` 출력이 바이트 단위로 같습니다. X3(NIST CTC-05)에서 작업기 시간은 유휴 4-CPU Linux에서 7.8–11.2초에서 6.6–8.6초로 줄었습니다. 부하 평균 4–7에서는 12.4–18.7초에서 10.8–14.4초로 줄었습니다(그 문서의 Studio 작업기 한도는 20.9초). 코퍼스 실행 490개는 116.3초에서 103.8초로 줄었습니다. 작업기 자체 컴파일 단계는 6초에서 17초로 늘었습니다.
