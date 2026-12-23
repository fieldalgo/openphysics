# Changed

## English

- Studio: **the 2D physics page's time estimates are fitted on the shipped examples.** Each example's measured run (one thread) is now within a factor of 2 of its estimate, or of its range; before, flow in time, Darcy flow and consolidation in time, the species channel and the fracture plate were 2.2 to 7 times off. Every type adds 0.08 s the run spends reading the document and writing its record. Flow in time takes 1.45e-4 s per triangle and step; Darcy flow and consolidation in time a part per step and a part per triangle and step; species transport a fitted power of the triangles; phase change per step and per triangle and step at both ends of its range; semiconductors 1.35 times the earlier fit. The fracture page counts the triangles of a mesh control that grades the size away from the crack's line (the shipped plate: 2,560 estimated, 3,024 meshed; before 800, marked a lower bound). Species transport in time, whose adaptive steps nothing bounds before the run, reads "at least about … s". The fit is post hoc, on the runs it is compared with. [Studio workspace](docs/packages/simcase/workspace.md#2d-physics).

## 한국어

- Studio: **2D 물리 화면의 시간 추정을 배포 예제로 맞췄습니다.** 이제 예제마다 잰 실행 시간(한 스레드)이 추정(또는 그 범위)의 2배 안에 듭니다. 전에는 시간에 따른 유동, 시간에 따른 다르시 유동과 압밀, 화학종 채널, 파괴 판이 2.2–7배 어긋났습니다. 모든 종류에 실행이 문서를 읽고 기록을 쓰는 0.08초를 더합니다. 시간에 따른 유동은 삼각형·걸음마다 1.45e-4초, 시간에 따른 다르시 유동과 압밀은 걸음마다의 몫과 삼각형·걸음마다의 몫, 화학종 수송은 삼각형 수의 맞춘 거듭제곱, 상변화는 범위의 두 끝에서 걸음마다와 삼각형·걸음마다, 반도체는 앞선 맞춤의 1.35배입니다. 파괴 화면은 균열 선에서 멀어지며 크기를 바꾸는 메시 제어의 삼각형을 셉니다(배포 판: 추정 2,560개, 메시 3,024개; 전에는 하한으로 표시한 800개). 적응 걸음을 실행 전에 아무것도 묶지 않는 시간에 따른 화학종 수송은 "적어도 약 …초"로 적습니다. 맞춤은 사후이며, 비교하는 바로 그 실행으로 맞췄습니다. [Studio 작업 공간](packages/simcase/workspace.md#2d-물리).
