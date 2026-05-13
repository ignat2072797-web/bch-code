"""
Алгоритм Евклида (Сугиямы) для декодирования кодов БЧХ.

Алгоритм решает ключевое уравнение:
S(x) * Lambda(x) = Omega(x) mod x^{2t}

где S(x) - многочлен синдромов, Lambda(x) - многочлен локаторов ошибок,
Omega(x) - многочлен оценок ошибок.
"""
from typing import Tuple, List
from src.galois_field import GF2m
from src.polynomial import Polynomial


def euclidean_algorithm(syndromes: List[int], field: GF2m, t: int) -> Tuple[Polynomial, Polynomial]:
    """
    Алгоритм Евклида для нахождения многочлена локаторов ошибок.

    Решает ключевое уравнение через расширенный алгоритм Евклида.

    Args:
        syndromes: список синдромов [S_0, S_1, ..., S_{2t-1}]
        field: поле GF(2^m)
        t: корректирующая способность кода

    Returns:
        (Lambda, Omega) - многочлены локаторов и оценок ошибок
    """
    # Построение многочлена синдромов S(x) = S_0 + S_1*x + ... + S_{2t-1}*x^{2t-1}
    S = Polynomial(syndromes, field)

    # Инициализация для расширенного алгоритма Евклида
    # r_{-1} = x^{2t}, r_0 = S(x)
    r_prev = Polynomial([0] * (2 * t) + [1], field)  # x^{2t}
    r_curr = S

    # t_{-1} = 0, t_0 = 1
    t_prev = Polynomial([0], field)
    t_curr = Polynomial([1], field)

    # Итерации алгоритма Евклида
    while r_curr.degree() >= t:
        # Деление r_prev на r_curr
        quotient, remainder = r_prev.divmod(r_curr)

        # Обновление r
        r_prev = r_curr
        r_curr = remainder

        # Обновление t: t_new = t_prev - quotient * t_curr
        t_new = t_prev - quotient * t_curr
        t_prev = t_curr
        t_curr = t_new

    # Lambda(x) = t_curr, Omega(x) = r_curr
    Lambda = t_curr
    Omega = r_curr

    # Нормализация Lambda(x) так, чтобы Lambda(0) = 1
    lambda_0 = Lambda.coeffs[0] if Lambda.coeffs else 1
    if lambda_0 != 1:
        inv = field.inverse(lambda_0)
        Lambda = Lambda.scale(inv)
        Omega = Omega.scale(inv)

    return Lambda, Omega


def sugiyama_algorithm(syndromes: List[int], field: GF2m, t: int) -> Tuple[Polynomial, Polynomial]:
    """
    Алгоритм Сугиямы (альтернативная формулировка алгоритма Евклида).

    Это более прямая реализация, специально адаптированная для декодирования БЧХ.

    Args:
        syndromes: список синдромов [S_1, S_2, ..., S_{2t}]
        field: поле GF(2^m)
        t: корректирующая способность кода

    Returns:
        (Lambda, Omega) - многочлены локаторов и оценок ошибок
    """
    # Построение многочлена синдромов
    # S(x) = S_1 + S_2*x + S_3*x^2 + ... + S_{2t}*x^{2t-1}
    S_coeffs = syndromes if syndromes else [0]
    S = Polynomial(S_coeffs, field)

    # Инициализация
    r = [Polynomial([0] * (2 * t + 1) + [1], field), S]  # r[0] = x^{2t}, r[1] = S(x)
    sigma = [Polynomial([0], field), Polynomial([1], field)]  # sigma[0] = 0, sigma[1] = 1

    i = 1

    # Основной цикл алгоритма
    while r[i].degree() >= t:
        i += 1

        # Деление r[i-2] на r[i-1]
        q, remainder = r[i - 2].divmod(r[i - 1])

        # r[i] = r[i-2] - q * r[i-1]
        r.append(remainder)

        # sigma[i] = sigma[i-2] - q * sigma[i-1]
        sigma_new = sigma[i - 2] - q * sigma[i - 1]
        sigma.append(sigma_new)

    # Lambda(x) = sigma[i], Omega(x) = r[i]
    Lambda = sigma[i]
    Omega = r[i]

    # Нормализация: делаем свободный коэффициент Lambda равным 1
    # (это правильная нормализация для многочлена локаторов ошибок)
    if Lambda.coeffs and Lambda.coeffs[0] != 0:
        normalizer = Lambda.coeffs[0]
        inv = field.inverse(normalizer)
        Lambda = Lambda.scale(inv)
        Omega = Omega.scale(inv)

    return Lambda, Omega


def forney_algorithm(error_positions: List[int], Lambda: Polynomial, Omega: Polynomial,
                    field: GF2m) -> List[Tuple[int, int]]:
    """
    Алгоритм Форни для вычисления величин ошибок.

    Используется для кодов Рида-Соломона и недвоичных кодов БЧХ.

    Args:
        error_positions: список позиций ошибок
        Lambda: многочлен локаторов ошибок
        Omega: многочлен оценок ошибок
        field: поле GF(2^m)

    Returns:
        список пар (позиция, величина_ошибки)
    """
    errors = []
    Lambda_prime = Lambda.derivative()

    for pos in error_positions:
        # X_i = alpha^{-pos} - локатор ошибки
        X_i = field.alpha_power(-pos)

        # Величина ошибки: e_i = -Omega(X_i^{-1}) / Lambda'(X_i^{-1})
        X_i_inv = field.inverse(X_i)

        omega_val = Omega.evaluate(X_i_inv)
        lambda_prime_val = Lambda_prime.evaluate(X_i_inv)

        if lambda_prime_val == 0:
            raise ValueError(f"Производная Lambda равна нулю в точке с позицией {pos}")

        error_magnitude = field.divide(omega_val, lambda_prime_val)

        errors.append((pos, error_magnitude))

    return errors
