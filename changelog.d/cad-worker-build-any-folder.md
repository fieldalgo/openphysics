# Fixed

## English

- CAD worker: **`build.py` run from another checkout reuses the SolidCraft build it finds.** The folder of `build.py` was part of the compiler flags of every SolidCraft crate, so the same SolidCraft checkout was compiled whole again for each folder the script ran from. The folder now goes to the compile of the worker alone: a build from a second folder takes 35 s instead of 14 minutes on 4 CPUs, gives the same executable to the byte, and still names no path of the machine it was built on.

## 한국어

- CAD 작업기: **다른 checkout에서 `build.py`를 돌려도 이미 있는 SolidCraft 빌드를 다시 씁니다.** `build.py`가 있는 폴더가 SolidCraft의 모든 crate의 컴파일 옵션에 들어가, 같은 SolidCraft checkout을 폴더마다 처음부터 다시 컴파일했습니다. 이제 이 폴더는 작업기를 컴파일할 때만 넘깁니다. 두 번째 폴더의 빌드는 CPU 4개에서 14분 대신 35초 걸리고, 실행 파일은 바이트까지 같으며, 전처럼 빌드한 컴퓨터의 경로가 남지 않습니다.
