> **선행 연구 안내 (2026-12-26 추가).** n = 11 의 전역 최적성은 이 저장소보다 먼저
> cszdwcs 가 GitHub 저장소 cszdwcs/square-disk-covering-11-12 에서 증명했다고 주장했습니다
> (원고와 인증서 2026-12-22, Lean 증명 커밋 2026-12-23, 아직 심사 전). 그쪽은 Voronoi 경계
> 모양을 모두 나열해 정수 쌍대 인증서로 하나씩 제외하고, 남은 하나를 Krawczyk 검사로 확정했으며,
> n = 12 최적성도 주장합니다(Python 인증서).
>
> 이 저장소(2026-12-25)는 그 결과를 모르고 진행한 독립 계산입니다. r* = 0.21251601649…,
> 위쪽 한계 r₁₁ ≤ r*, 국소 최적성은 그쪽 결과와 겹칩니다. 이 저장소에만 있는 것은
> r*² 이 정수 계수 44차 기약 다항식의 근이라는 계산(r* 는 88차 대수적 수)과,
> 국소 최적성의 독립 확인입니다.
>
> *Prior work.* Global optimality for n = 11 was claimed earlier by cszdwcs
> (GitHub: cszdwcs/square-disk-covering-11-12; manuscript and certificates 2026-12-22,
> Lean proof commit 2026-12-23, not yet peer-reviewed), via enumeration of Voronoi boundary
> patterns, integer dual certificates and a final Krawczyk test; they also claim n = 12
> (Python certificates). This repository (2026-12-25) is an independent computation made
> without knowledge of that work. The value of r*, the upper bound and local optimality
> overlap with it; new here are the minimal polynomial of r*² (degree 44, irreducible over
> the integers; r* has degree 88) and an independent check of local optimality.

# 같은 원 11개로 단위 정사각형 덮기: 부분 결과

**전역 최적성은 증명하지 못했습니다.** 이 저장소가 증명하는 것은 아래 세 가지입니다.
- 최고 기록 배치 C* 와 그 반지름 r* 를 방정식계의 해로 정확히 정의하고, 해의 존재와 유일성을 Krawczyk 검사로 확인.
- 위쪽 한계 r₁₁ ≤ r* (구간 산술).
- C* 의 엄밀한 국소 최적성: 각 중심 좌표를 ±1.5×10⁻⁴ 안에서 움직인 배치는 r* 보다 작은 반지름으로 정사각형을 덮지 못함.

작성일 2026-12-25 (KST). 계산과 문서 작성에 AI Assistant 를 사용함.

*English summary.* Partial results on covering the unit square with 11 equal disks. The best known configuration
(Melissen–Schuur 1996) is pinned down exactly as the solution of a 10-variable Lagrange system, with existence and
uniqueness checked by a Krawczyk test (r* = 0.212516016493183845870122839809844…). The upper bound r₁₁ ≤ r* is verified
in interval arithmetic, including a proof that the four corners are covered exactly (a consequence of stationarity).
Strict local optimality is proved on the box |c_i − c*_i|∞ ≤ 1.5×10⁻⁴ via a strongly convex Lagrangian of 14 Voronoi-type
lower-bound functions (third-order interval Taylor bound plus exact rational Cholesky). Global optimality is not proved:
the covering radius grows only quadratically on a 9-dimensional cone of directions, which defeats test-point branch and bound.

## 배경
- 배치는 Melissen–Schuur (Electronic Journal of Combinatorics 3, R32, 1996) 가 담금질 탐색으로 찾고 최적이라고 추측한 것과 같습니다.
- 2026-12 기준 증명 주장은 n ≤ 10 까지입니다 (Kalczynski–Drezner–Brimberg arXiv 2612.20036, Fischetti Zenodo 24997291, 둘 다 미검토). n = 11 증명 주장은 찾지 못했습니다.

## 결과
| 항목 | 상태 | 파일 |
|---|---|---|
| C* 와 r* 의 정확한 정의, 존재·유일 | 확인 (Krawczyk, 50자리 구간) | `src/krawczyk.py`, `results/krawczyk.log` |
| r*² 의 최소다항식 (정수 계수 44차, r* 는 88차 대수적 수) | 소거 계산 + 400자리 값으로 인수 확인 | `results/minpoly_r_squared.txt`, `work/minpoly_step*.py` |
| r₁₁ ≤ r* | 확인 (보로노이 후보 385개 + 모서리 4개, 실패 0) | `src/upper.py`, `results/upper.log` |
| 국소 최적성 (±1.5×10⁻⁴) | 확인 (구조 타당성 + 헤세 양의 정부호) | `src/local.py`, `src/hd.py`, `results/local.log` |
| 전역 최적성 r₁₁ = r* | **미해결** | `PROOF.md` 4절 |

자세한 증명과 막힌 이유는 `PROOF.md` 에 있습니다.

## 실행
```
python3 -m pip install mpmath numpy scipy
python3 src/krawczyk.py
python3 src/upper.py
python3 -c "import mpmath as mp, importlib.util as u; s=u.spec_from_file_location('l','src/local.py'); L=u.module_from_spec(s); s.loader.exec_module(L); d=mp.mpf('1.5e-4'); print(L.check(d, hess=False), L.hess_taylor(d))"
```

## 폴더
- `src/`: 증명 스크립트와 실험용 분기한정 탐색기 `cover3.cpp` (전역 증명에는 쓰지 못함)
- `work/`: 수치 최적화(`opt.py`, 무작위 시작 240회), 승수 분석(`kkt.py`, `kkt10.py`, `sharp.py`), 고정밀 해(`hp.py`), 진단 스크립트
- `results/`: 검사 출력
