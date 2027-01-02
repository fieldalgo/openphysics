# Added

## English

- `simcase`: `simcase run --resume` goes on with a multiphysics sweep that was interrupted, killed or ended by an error. It solves the points that the output folder does not have, with `--workers` too, and the folder is then that of a run in one go but for the times, the `reused` lists and the log of the first point after the break. The folder of another document or another version of simcase, and one that a process is still solving, are refused with the reason and left as they are. While points are left the folder of a sweep has a new file, `unfinished.json`, which names the version. See [sweeps](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points).

## 한국어

- `simcase`: `simcase run --resume`이 중단되거나 죽거나 오류로 끝난 다중물리 sweep을 이어 풉니다. 출력 폴더에 없는 지점만 풀고(`--workers`도 됨), 그 폴더는 시간, `reused`, 끊긴 뒤 첫 지점의 기록 말고는 한 번에 푼 폴더와 같습니다. 다른 문서나 다른 버전의 simcase로 푼 폴더와 아직 다른 프로세스가 풀고 있는 폴더는 까닭을 말하고 거부하며 그대로 둡니다. 남은 지점이 있는 동안 sweep의 폴더에는 버전을 적은 새 파일 `unfinished.json`이 있습니다. [sweep](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)을 보십시오.
