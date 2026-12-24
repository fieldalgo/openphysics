# Fixed

## English

- CAD worker: **a spline face the kernel reads loosely as a torus is meshed on its spline.** The kernel takes a
  spline face for a torus when circles through its points agree within 1e-4 of the body's size. On NIST CTC-02
  AP242 e2 that torus lies 0.13 mm from face 2893, and the face was refused `off_surface` at the default curve
  tolerance of 0.1 mm. A face whose kernel tessellation points lie farther than the request's curve tolerance from
  its torus is now sampled on its spline; CTC-02 e2 meshes at h 116.7, 58.4 and 29.2 mm. The face table and the
  PLC's `curved` keep the kernel's kind, `torus`, with sampling `projection`. A contact on such a face between two
  independent bodies is refused as a contact on a free-form face is. Every other face is sampled as before.

## 한국어

- CAD 작업기: **커널이 느슨하게 토러스로 읽는 스플라인 면을 그 스플라인 위에서 메시합니다.** 커널은 스플라인 면의 점을
  지나는 원들이 몸체 크기의 1e-4 안에서 맞으면 그 면을 토러스로 봅니다. NIST CTC-02 AP242 e2에서는 그 토러스가 면
  2893에서 0.13 mm 떨어져 있어, 기본 곡선 허용오차 0.1 mm에서 `off_surface`로 거부되었습니다. 이제 커널 테셀레이션의
  점이 요청의 곡선 허용오차보다 토러스에서 멀리 있는 면은 스플라인 위에서 표본합니다. CTC-02 e2는 h 116.7, 58.4,
  29.2 mm에서 메시됩니다. 면 표와 PLC의 `curved`는 커널의 종류 `torus`를 그대로 쓰고, sampling은 `projection`입니다.
  그런 면에서 서로 독립인 두 몸체가 닿으면 자유곡면의 접촉처럼 거부됩니다. 다른 면은 모두 전과 같이 표본합니다.
