"""
등가원리로 본 빛의 휘어짐: 뉴턴 중력 수치 시뮬레이션

빛을 속력 c로 움직이는 입자로 보고, 태양 표면을 스치며 지나가는 동안
중력 가속도 a = -GM r / |r|^3 을 짧은 시간 간격 dt마다 더해 경로를 계산한다.
끝에서 꺾인 각을 손계산 값 2GM/(c^2 R) 과 비교한다.

실행: python light_bending.py
"""
import math

GM = 1.32712440018e20   # 태양의 G*M [m^3/s^2]
c = 299792458.0         # 빛의 속력 [m/s]
R = 6.957e8             # 태양 반지름 [m]
RAD2ARCSEC = 180 / math.pi * 3600


def acc(x, y):
    """위치 (x, y)에서의 중력 가속도 a = -GM r / |r|^3"""
    r3 = (x * x + y * y) ** 1.5
    return -GM * x / r3, -GM * y / r3


def simulate(dt, L_over_R=1000, method="verlet"):
    """왼쪽 (-L, R)에서 속도 (c, 0)으로 출발해 x = L에 도달할 때까지 적분한다.
    돌려주는 값: (휘는 각 [rad], 반복 횟수)"""
    L = L_over_R * R
    x, y = -L, R
    vx, vy = c, 0.0
    n = 0
    ax, ay = acc(x, y)
    while x < L:
        if method == "verlet":
            # 속도를 dt/2만큼 갱신 -> 위치를 dt만큼 갱신 -> 새 가속도 -> 속도를 dt/2만큼 갱신
            vx += 0.5 * ax * dt
            vy += 0.5 * ay * dt
            x += vx * dt
            y += vy * dt
            ax, ay = acc(x, y)
            vx += 0.5 * ax * dt
            vy += 0.5 * ay * dt
        else:
            # 오일러: 지금 가속도로 위치와 속도를 한 번에 갱신
            ax, ay = acc(x, y)
            x += vx * dt
            y += vy * dt
            vx += ax * dt
            vy += ay * dt
        n += 1
    return math.atan2(-vy, vx), n


def theory(L_over_R=None):
    """손계산 값. L_over_R를 주면 출발 거리가 유한할 때의 값 θ·L/√(R²+L²)"""
    th = 2 * GM / (c ** 2 * R)
    if L_over_R is None:
        return th
    L = L_over_R * R
    return th * L / math.hypot(R, L)


if __name__ == "__main__":
    print(f"손계산 2GM/(c^2 R) = {theory() * RAD2ARCSEC:.5f} 각초\n")
    print(f"{'방법':<8}{'dt (s)':>8}{'L/R':>7}{'반복 횟수':>12}{'휘는 각 (″)':>14}{'상대 오차':>12}")
    for method in ("verlet", "euler"):
        for dt in (0.01, 1, 10, 100):
            for LR in (1000,):
                th, n = simulate(dt, LR, method)
                err = (th - theory(LR)) / theory(LR)
                print(f"{method:<8}{dt:>8}{LR:>7}{n:>12,}{th * RAD2ARCSEC:>14.5f}{err:>12.2e}")
