# Added

## English

- The manual CAD worker wheels workflow also builds the eight release wheels and
  meshloom's platform wheels from the same commit, and on Linux (x86_64 and
  aarch64), macOS (arm64 and x86_64) and Windows with Python 3.12 and 3.15
  installs the product, the mesher and the CAD worker from those wheels only,
  then opens a STEP file in the installed Studio and meshes it and solves a heat
  and a structural run against closed forms (tools/check_cad_wheel_install.py).
  Nothing is uploaded.

## 한국어

- 수동 실행 «CAD worker wheels» 워크플로가 같은 커밋에서 릴리스 휠 여덟과
  meshloom 플랫폼 휠도 만들고, Linux(x86_64·aarch64), macOS(arm64·x86_64),
  Windows에서 Python 3.12·3.15로 제품·메셔·CAD 작업기를 그 휠만으로 설치한 뒤,
  설치된 Studio에서 STEP 파일을 열어 메시를 만들고 열과 구조 해석을 닫힌 식과
  견줍니다(tools/check_cad_wheel_install.py). 아무것도 올리지 않습니다.
