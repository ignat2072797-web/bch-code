"""
Декодирование с подробным логгированием алгоритма Евклида.

Показывает:
- Синдромы
- Многочлен синдромов S(x)
- Промежуточные шаги алгоритма Евклида
- Многочлен локаторов ошибок Λ(x)
- Многочлен оценок ошибок Ω(x)
- Процесс поиска корней методом Ченя
- Найденные позиции ошибок
"""
from src.bch_decoder import BCHDecoder
from src.galois_field import GF2m
from src.polynomial import Polynomial
from src.berlekamp_massey import compute_syndromes


def polynomial_to_vector(poly_powers, length):
    """Преобразование многочлена (список степеней) в вектор."""
    vector = [0] * length
    for power in poly_powers:
        if power < length:
            vector[power] = 1
    return vector


def vector_to_polynomial_str(vector):
    """Преобразование вектора в строковое представление многочлена."""
    powers = [i for i, bit in enumerate(vector) if bit == 1]
    if not powers:
        return "0"

    terms = []
    for p in reversed(powers):
        if p == 0:
            terms.append("1")
        elif p == 1:
            terms.append("x")
        else:
            terms.append(f"x^{p}")

    return " + ".join(terms)


def poly_repr(poly):
    """Красивое представление многочлена."""
    if poly.coeffs == [0]:
        return "0"

    terms = []
    for i, coef in enumerate(poly.coeffs):
        if coef != 0:
            if i == 0:
                terms.append(f"{coef}")
            elif i == 1:
                if coef == 1:
                    terms.append("x")
                else:
                    terms.append(f"{coef}x")
            else:
                if coef == 1:
                    terms.append(f"x^{i}")
                else:
                    terms.append(f"{coef}x^{i}")

    return " + ".join(reversed(terms)) if terms else "0"


def poly_repr_alpha(poly, field):
    """Представление многочлена через степени α."""
    if poly.coeffs == [0]:
        return "0"

    terms = []
    for i, coef in enumerate(poly.coeffs):
        if coef != 0:
            # Представление коэффициента через α
            if coef == 1:
                coef_str = "1"
            else:
                power = field.log_table[coef]
                coef_str = f"α^{power}" if power > 0 else "1"

            # Формирование члена
            if i == 0:
                terms.append(coef_str)
            elif i == 1:
                if coef == 1:
                    terms.append("x")
                else:
                    terms.append(f"{coef_str}·x")
            else:
                if coef == 1:
                    terms.append(f"x^{i}")
                else:
                    terms.append(f"{coef_str}·x^{i}")

    return " + ".join(reversed(terms)) if terms else "0"


def euclidean_with_logging(syndromes, field, t):
    """
    Алгоритм Евклида с подробным логгированием.
    """
    print("\n" + "=" * 70)
    print("АЛГОРИТМ ЕВКЛИДА (ДЕТАЛЬНО)")
    print("=" * 70)

    # Построение многочлена синдромов
    S = Polynomial(syndromes, field)

    print("\nМногочлен синдромов S(x):")
    print(f"  Коэффициенты: {S.coeffs}")
    print(f"  S(x) = {poly_repr(S)}")
    print(f"  deg(S) = {S.degree()}")

    # Инициализация для расширенного алгоритма Евклида
    r_prev = Polynomial([0] * (2 * t) + [1], field)  # x^{2t}
    r_curr = S

    t_prev = Polynomial([0], field)
    t_curr = Polynomial([1], field)

    print(f"\nИнициализация:")
    print(f"  r₋₁(x) = x^{2*t}")
    print(f"  r₀(x) = S(x)")
    print(f"  t₋₁(x) = 0")
    print(f"  t₀(x) = 1")

    iteration = 0

    # Итерации алгоритма Евклида
    while r_curr.degree() >= t:
        iteration += 1
        print(f"\n{'='*70}")
        print(f"Итерация {iteration}")
        print(f"{'='*70}")

        print(f"\nТекущее состояние:")
        print(f"  r_{iteration-1}(x) = {poly_repr(r_prev)}")
        print(f"  deg(r_{iteration-1}) = {r_prev.degree()}")
        print(f"  r_{iteration}(x) = {poly_repr(r_curr)}")
        print(f"  deg(r_{iteration}) = {r_curr.degree()}")

        # Деление r_prev на r_curr
        quotient, remainder = r_prev.divmod(r_curr)

        print(f"\nДеление r_{iteration-1}(x) на r_{iteration}(x):")
        print(f"  Частное q_{iteration}(x) = {poly_repr(quotient)}")
        print(f"  Остаток r_{iteration+1}(x) = {poly_repr(remainder)}")
        print(f"  deg(r_{iteration+1}) = {remainder.degree()}")

        # Обновление r
        r_prev = r_curr
        r_curr = remainder

        # Обновление t: t_new = t_prev - quotient * t_curr
        t_new = t_prev - quotient * t_curr

        print(f"\nОбновление t:")
        print(f"  t_{iteration-1}(x) = {poly_repr(t_prev)}")
        print(f"  t_{iteration}(x) = {poly_repr(t_curr)}")
        print(f"  t_{iteration+1}(x) = t_{iteration-1}(x) - q_{iteration}(x) * t_{iteration}(x)")
        print(f"  t_{iteration+1}(x) = {poly_repr(t_new)}")

        t_prev = t_curr
        t_curr = t_new

        print(f"\nПроверка условия: deg(r_{iteration+1}) = {r_curr.degree()} >= t = {t}?", end=" ")
        if r_curr.degree() >= t:
            print("ДА, продолжаем")
        else:
            print("НЕТ, останавливаемся")

    # Lambda(x) = t_curr, Omega(x) = r_curr
    Lambda = t_curr
    Omega = r_curr

    print(f"\n{'='*70}")
    print("РЕЗУЛЬТАТ АЛГОРИТМА ЕВКЛИДА")
    print(f"{'='*70}")
    print(f"\nМногочлен локаторов ошибок Λ(x):")
    print(f"  Коэффициенты: {Lambda.coeffs}")
    print(f"  Λ(x) = {poly_repr(Lambda)}")
    print(f"  Λ(x) = {poly_repr_alpha(Lambda, field)} (через степени α)")
    print(f"  deg(Λ) = {Lambda.degree()}")

    print(f"\nМногочлен оценок ошибок Ω(x):")
    print(f"  Коэффициенты: {Omega.coeffs}")
    print(f"  Ω(x) = {poly_repr(Omega)}")
    print(f"  Ω(x) = {poly_repr_alpha(Omega, field)} (через степени α)")
    print(f"  deg(Ω) = {Omega.degree()}")

    # Нормализация: делаем свободный коэффициент Lambda равным 1
    if Lambda.coeffs and Lambda.coeffs[0] != 0:
        normalizer = Lambda.coeffs[0]
        print(f"\nНормализация (Lambda(0) = {normalizer} → 1):")
        inv = field.inverse(normalizer)
        print(f"  Умножаем на {inv} = 1/{normalizer}")
        Lambda = Lambda.scale(inv)
        Omega = Omega.scale(inv)
        print(f"  Λ(x) = {poly_repr(Lambda)}")
        print(f"  Λ(x) = {poly_repr_alpha(Lambda, field)} (через степени α)")
        print(f"  Ω(x) = {poly_repr(Omega)}")
        print(f"  Ω(x) = {poly_repr_alpha(Omega, field)} (через степени α)")

    return Lambda, Omega


def chien_search_with_logging(Lambda, field, n):
    """
    Метод Ченя с подробным логгированием.
    """
    print("\n" + "=" * 70)
    print("МЕТОД ЧЕНЯ (ПОИСК КОРНЕЙ)")
    print("=" * 70)

    error_positions = []

    print(f"\nПроверяем все элементы поля α^(-i) для i = 0..{n-1}:")
    print(f"Ищем корни многочлена Λ(x) = {poly_repr(Lambda)}")

    for i in range(n):
        alpha_inv_i = field.alpha_power(-i)
        value = Lambda.evaluate(alpha_inv_i)

        if value == 0:
            print(f"  i = {i:2d}: Λ(α^(-{i:2d})) = Λ({alpha_inv_i:3d}) = {value} → ✓ КОРЕНЬ!")
            error_positions.append(i)
        elif i < 3 or (n - i) <= 3 or len(error_positions) > 0:
            status = "✓ КОРЕНЬ!" if value == 0 else ""
            print(f"  i = {i:2d}: Λ(α^(-{i:2d})) = Λ({alpha_inv_i:3d}) = {value:3d} {status}")

    if n > 10 and len(error_positions) < n:
        print(f"  ... (остальные проверки не показаны)")

    print(f"\n{'='*70}")
    print(f"НАЙДЕНО КОРНЕЙ: {len(error_positions)}")
    print(f"Позиции ошибок: {error_positions}")
    print(f"{'='*70}")

    return error_positions


def main():
    print("=" * 70)
    print("ДЕКОДИРОВАНИЕ АЛГОРИТМОМ ЕВКЛИДА С ДЕТАЛЬНЫМ ЛОГГИРОВАНИЕМ")
    print("=" * 70)

    # Параметры кода
    n = 15
    k = 7
    t = 2
    m = 4

    print(f"\nПараметры кода БЧХ({n}, {k}, {t}):")
    print(f"  n = {n} (длина кодового слова)")
    print(f"  k = {k} (информационных бит)")
    print(f"  t = {t} (исправляемых ошибок)")
    print(f"  m = {m} (степень поля GF(2^{m}))")
    print(f"  Проверочных бит: {n - k}")

    # Кодовое слово: c(x) = x^14 + x^13 + x^11 + x^9 + x^8 + x^5 + x + 1
    codeword_powers = [14, 13, 11, 9, 8, 5, 1, 0]
    codeword = polynomial_to_vector(codeword_powers, n)

    print("\n" + "=" * 70)
    print("ИСХОДНОЕ КОДОВОЕ СЛОВО")
    print("=" * 70)
    print(f"c(x) = {vector_to_polynomial_str(codeword)}")
    print(f"Вектор: {codeword}")

    # Добавляем ошибки: e(x) = x^7 + x^13
    error_powers = [13, 7]
    error_vector = polynomial_to_vector(error_powers, n)

    print("\n" + "=" * 70)
    print("ВЕКТОР ОШИБОК")
    print("=" * 70)
    print(f"e(x) = {vector_to_polynomial_str(error_vector)}")
    print(f"Вектор: {error_vector}")
    print(f"Позиции ошибок: {error_powers}")

    # Принятое слово
    received = [(codeword[i] ^ error_vector[i]) for i in range(n)]

    print("\n" + "=" * 70)
    print("ПРИНЯТОЕ СЛОВО r(x) = c(x) + e(x)")
    print("=" * 70)
    print(f"r(x) = {vector_to_polynomial_str(received)}")
    print(f"Вектор: {received}")

    # Создание декодера
    decoder = BCHDecoder(n=n, t=t, m=m)
    field = decoder.field

    # Вычисление синдромов
    print("\n" + "=" * 70)
    print("ВЫЧИСЛЕНИЕ СИНДРОМОВ")
    print("=" * 70)

    alpha_powers = list(range(1, 2 * t + 1))
    syndromes = compute_syndromes(received, alpha_powers, field, 2 * t)

    print(f"\nСиндромы принятого слова:")
    for i, (power, s) in enumerate(zip(alpha_powers, syndromes), 1):
        if s == 0:
            alpha_repr = "0"
        else:
            s_power = field.log_table[s]
            alpha_repr = f"α^{s_power}"
        print(f"  S_{power} = R(α^{power}) = {s:3d} (0x{s:02x}, двоичное: {s:04b}) = {alpha_repr}")

    print(f"\nВектор синдромов:")
    print(f"  Целые числа: {syndromes}")
    syndrome_powers = []
    for s in syndromes:
        if s == 0:
            syndrome_powers.append("0")
        else:
            syndrome_powers.append(f"α^{field.log_table[s]}")
    print(f"  Через α:     [{', '.join(syndrome_powers)}]")

    if all(s == 0 for s in syndromes):
        print("\n✓ Все синдромы = 0 → Ошибок нет")
        return

    # Алгоритм Евклида с логгированием
    Lambda, Omega = euclidean_with_logging(syndromes, field, t)

    # Метод Ченя с логгированием
    error_positions = chien_search_with_logging(Lambda, field, n)

    # Исправление ошибок
    print("\n" + "=" * 70)
    print("ИСПРАВЛЕНИЕ ОШИБОК")
    print("=" * 70)

    decoded = received[:]
    for pos in error_positions:
        print(f"  Инвертируем бит в позиции {pos}: {decoded[pos]} → {1 - decoded[pos]}")
        decoded[pos] = 1 - decoded[pos]

    print(f"\nДекодированное слово:")
    print(f"  Многочлен: {vector_to_polynomial_str(decoded)}")
    print(f"  Вектор: {decoded}")

    # Проверка результата
    print("\n" + "=" * 70)
    print("ПРОВЕРКА РЕЗУЛЬТАТА")
    print("=" * 70)

    decoded_syndromes = decoder._compute_syndromes(decoded)
    all_zero = all(s == 0 for s in decoded_syndromes)

    print(f"Синдромы декодированного слова:")
    for i, s in enumerate(decoded_syndromes, 1):
        print(f"  S_{i} = {s}")

    if all_zero:
        print("\n✓ УСПЕХ! Все синдромы = 0 → Валидное кодовое слово")
    else:
        print("\n✗ ОШИБКА! Не все синдромы нулевые")

    print(f"\nНайдено и исправлено ошибок: {len(error_positions)}")
    print(f"Позиции ошибок: {error_positions}")

    # Сравнение с исходным
    if decoded == codeword:
        print("\n✓ ОТЛИЧНО! Декодированное слово совпадает с исходным c(x)")
    else:
        print("\n✗ Декодированное слово НЕ совпадает с исходным")

    if sorted(error_positions) == sorted(error_powers):
        print(f"✓ Найдены правильные позиции ошибок: {sorted(error_powers)}")
    else:
        print(f"✗ Позиции ошибок не совпадают!")


if __name__ == "__main__":
    main()
