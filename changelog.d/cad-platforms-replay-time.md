# Changed

## English

- **CAD on macOS and Windows also runs the replay-time cases X3t and LM5.** X3t replays NIST CTC-05 for meshing at h 8 mm and fails above an absolute 16.75 s (stage 7c section 3.4). LM5 meshes and solves the F = 400 model, whose replay has failed on CI near the old 20 s limit. Their times are now measured on macOS and Windows as well as Linux. The job now expects eleven cases. [Development](docs/development.md#cad-on-macos-and-windows).

## 한국어

- **macOS·Windows의 CAD 워크플로가 replay 시간 사례 X3t와 LM5도 돌립니다.** X3t는 NIST CTC-05를 h 8 mm로 메시용 replay하고, 절대 16.75 s를 넘기면 실패합니다(7c단계 3.4절). LM5는 F = 400 모델을 메시하고 풉니다. 이 모델의 replay는 옛 20 s 한도 가까이에서 CI에서 실패한 적이 있습니다. 이제 두 사례의 시간을 Linux뿐 아니라 macOS와 Windows에서도 잽니다. 이 job은 이제 사례 열한 개를 기대합니다. [개발](development.md#macoswindows의-cad).
