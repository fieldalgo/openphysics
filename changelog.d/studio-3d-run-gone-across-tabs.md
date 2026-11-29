# Fixed

## English

- `simcase` Studio: **a 3D run record whose run another tab pushed out offers Recompute.** The server keeps the newest 10 successful 3D runs over all its tabs, so two tabs that run 6 times each leave the first tab's Runs 1 and 2 with no run on the server; their Probe, Section, Surface (CSV) and Cut (CSV) answered 404 while the record still offered them. A record now asks the server when it is shown, and a refused cut or probe is read the same way: a run that is gone makes the record offer Recompute, saying "Run 1 is no longer on the server (the server keeps the newest 10 runs); recompute it to cut, probe or export." in Messages and on the record. Recompute makes it live again. Checks Z1-tabs-a, Z1-tabs-b (browser) and the Z1 across tabs unit test. [3D view, limits](docs/packages/simcase/studio_3d.md#limits).

## 한국어

- `simcase` Studio: **다른 탭이 실행을 밀어낸 3D 실행 기록은 Recompute를 내놓습니다.** 서버는 모든 탭을 합해 최근 성공한 3D 실행 10개를 두므로, 두 탭이 각각 6번 실행하면 첫 탭의 Run 1과 2는 서버에 실행이 없습니다. 그 기록은 여전히 Probe, Section, Surface (CSV), Cut (CSV)를 내놓았고, 이들은 404로 답했습니다. 이제 기록은 보일 때 서버에 묻고, 거부된 단면이나 탐침도 같이 읽습니다: 실행이 없으면 기록은 Recompute를 내놓으며 Messages와 기록에 "Run 1 is no longer on the server (the server keeps the newest 10 runs); recompute it to cut, probe or export."라고 씁니다. Recompute하면 다시 살아납니다. 확인 Z1-tabs-a, Z1-tabs-b(브라우저)와 Z1 across tabs 단위 시험. [3D 보기, 한계](packages/simcase/studio_3d.md#한계).
