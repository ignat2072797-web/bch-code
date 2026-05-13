"""
Декодирование с подробным логгированием всех промежуточных шагов.

Показывает:
- Синдромы
- Промежуточные шаги алгоритма Берлекэмпа-Месси
- Многочлен локаторов ошибок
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


def berlekamp_massey_with_logging(syndromes, field):
    """
    Алгоритм Берлекэмпа-Месси с подробным логгированием.
    """
    n = len(syndromes)

    print("\n" + "=" * 70)
    print("АЛГОРИТМ БЕРЛЕКЭМПА-МЕССИ (ДЕТАЛЬНО)")
    print("=" * 70)

    # Инициализация
    Lambda = Polynomial([1], field)
    B = Polynomial([1], field)
    L = 0
    m = 1
    b = 1

    print("\nИнициализация:")
    print(f"  Λ(x) = {Lambda.coeffs}")
    print(f"  B(x) = {B.coeffs}")
    print(f"  L = {L}, m = {m}, b = {b}")

    for r in range(n):
        print(f"\n{'='*70}")
        print(f"Итерация r = {r}")
        print(f"{'='*70}")

        # Вычисление невязки
        Delta = syndromes[r]

        for i in range(1, L + 1):
            if i < len(Lambda.coeffs):
                term = field.multiply(Lambda.coeffs[i], syndromes[r - i])
                Delta = field.add(Delta, term)
                print(f"  Δ += Λ_{i} * S_{r-i+1} = {Lambda.coeffs[i]} * {syndromes[r-i]} = {term}")

        print(f"\nНевязка Δ = {Delta} (0x{Delta:x})")

        if Delta == 0:
            print(f"  → Δ = 0, увеличиваем m")
            m += 1
        else:
            print(f"  → Δ ≠ 0, обновляем Λ(x)")

            T = Polynomial(Lambda.coeffs[:], field)
            print(f"  T(x) = Λ(x) = {T.coeffs}")

            # Вычисление коэффициента Delta / b
            coef = field.divide(Delta, b)
            print(f"  coef = Δ/b = {Delta}/{b} = {coef}")

            # Создание x^m * B(x)
            xm_B_coeffs = [0] * m + B.coeffs
            xm_B = Polynomial(xm_B_coeffs, field)
            print(f"  x^{m} * B(x) = {xm_B.coeffs}")

            # Вычитание
            correction = xm_B.scale(coef)
            print(f"  correction = {coef} * x^{m} * B(x) = {correction.coeffs}")

            Lambda = Lambda - correction
            print(f"  Λ(x) = Λ(x) - correction = {Lambda.coeffs}")

            if 2 * L <= r:
                print(f"  2*L = {2*L} <= r = {r}, обновляем L, B, b")
                L = r + 1 - L
                B = T
                b = Delta
                m = 1
                print(f"  Новые значения: L = {L}, b = {b}, m = {m}")
                print(f"  B(x) = {B.coeffs}")
            else:
                print(f"  2*L = {2*L} > r = {r}, только увеличиваем m")
                m += 1

        print(f"\nТекущее состояние:")
        print(f"  Λ(x) = {Lambda.coeffs}")
        print(f"  L = {L}, m = {m}, b = {b}")

    print("\n" + "=" * 70)
    print("РЕЗУЛЬТАТ АЛГОРИТМА БЕРЛЕКЭМПА-МЕССИ")
    print("=" * 70)
    print(f"Многочлен локаторов ошибок Λ(x) = {Lambda.coeffs}")
    print(f"Степень Λ(x) = {Lambda.degree()}")

    return Lambda


def chien_search_with_logging(Lambda, field, n):
    """
    Метод Ченя с подробным логгированием.
    """
    print("\n" + "=" * 70)
    print("МЕТОД ЧЕНЯ (ПОИСК КОРНЕЙ)")
    print("=" * 70)

    error_positions = []

    print(f"\nПроверяем все элементы поля α^(-i) для i = 0..{n-1}:")

    for i in range(n):
        alpha_inv_i = field.alpha_power(-i)
        value = Lambda.evaluate(alpha_inv_i)

        if value == 0:
            print(f"  i = {i:2d}: α^(-{i:2d}) = {alpha_inv_i:3d} (0x{alpha_inv_i:02x}) → Λ(α^(-{i})) = {value} ✓ КОРЕНЬ!")
            error_positions.append(i)
        elif i < 5 or (n - i) <= 5:  # Показываем первые и последние 5
            print(f"  i = {i:2d}: α^(-{i:2d}) = {alpha_inv_i:3d} (0x{alpha_inv_i:02x}) → Λ(α^(-{i})) = {value}")

    if n > 10:
        print(f"  ... (пропущено {n-10} проверок)")

    print(f"\n{'='*70}")
    print(f"НАЙДЕНО КОРНЕЙ: {len(error_positions)}")
    print(f"Позиции ошибок: {error_positions}")
    print(f"{'='*70}")

    return error_positions


def main():
    print("=" * 70)
    print("ДЕКОДИРОВАНИЕ С ДЕТАЛЬНЫМ ЛОГГИРОВАНИЕМ")
    print("=" * 70)

    # Параметры кода
    n = 15
    k = 7
    t = 2  # БЧХ(15, 7, 2) - максимум для этих параметров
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

    # Проверяем, что это валидное кодовое слово
    decoder = BCHDecoder(n=n, t=t, m=m)
    codeword_syndromes = decoder._compute_syndromes(codeword)

    print(f"\nСиндромы кодового слова:")
    all_zero = all(s == 0 for s in codeword_syndromes)
    for i, s in enumerate(codeword_syndromes, 1):
        print(f"  S_{i} = {s:3d} (0x{s:02x})")

    if all_zero:
        print("✓ Все синдромы = 0 → Валидное кодовое слово")
    else:
        print("✗ ВНИМАНИЕ: Не все синдромы нулевые!")
        print("Это означает, что c(x) НЕ является кодовым словом БЧХ(15, 7, 2)")
        print("Продолжаем как будто это принятое слово с ошибками...")

    # Добавляем ошибки: e(x) = x^7 + x^13
    error_powers = [13, 7]
    error_vector = polynomial_to_vector(error_powers, n)

    print("\n" + "=" * 70)
    print("ВЕКТОР ОШИБОК")
    print("=" * 70)
    print(f"e(x) = {vector_to_polynomial_str(error_vector)}")
    print(f"Вектор: {error_vector}")
    print(f"Позиции ошибок: {error_powers}")

    # Принятое слово: r(x) = c(x) + e(x) (в GF(2) сложение = XOR)
    received = [(codeword[i] ^ error_vector[i]) for i in range(n)]

    print("\n" + "=" * 70)
    print("ПРИНЯТОЕ СЛОВО r(x) = c(x) + e(x)")
    print("=" * 70)
    print(f"r(x) = {vector_to_polynomial_str(received)}")
    print(f"Вектор: {received}")

    print("\n" + "=" * 70)
    print("ВЫЧИСЛЕНИЕ СИНДРОМОВ")
    print("=" * 70)

    field = decoder.field
    alpha_powers = list(range(1, 2 * t + 1))
    syndromes = compute_syndromes(received, alpha_powers, field, 2 * t)

    print(f"\nСиндромы принятого слова:")
    for i, (power, s) in enumerate(zip(alpha_powers, syndromes), 1):
        print(f"  S_{power} = R(α^{power}) = {s:3d} (0x{s:02x})")

    if all(s == 0 for s in syndromes):
        print("\n✓ Все синдромы = 0 → Ошибок нет")
        return
    else:
        print("\n→ Обнаружены ошибки, начинаем декодирование...")

    # Алгоритм Берлекэмпа-Месси с логгированием
    Lambda = berlekamp_massey_with_logging(syndromes, field)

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
        print("\n✓ УСПЕХ! Все синдромы = 0 → Декодированное слово является валидным кодовым словом")
    else:
        print("\n✗ ОШИБКА! Не все синдромы нулевые")

    print(f"\nНайдено и исправлено ошибок: {len(error_positions)}")
    print(f"Позиции ошибок: {error_positions}")

    # Сравнение с исходным кодовым словом
    if decoded == codeword:
        print("\n✓ ОТЛИЧНО! Декодированное слово совпадает с исходным кодовым словом c(x)")
    else:
        print("\n✗ Декодированное слово НЕ совпадает с исходным")
        print(f"  Исходное:       {codeword}")
        print(f"  Декодированное: {decoded}")

    # Проверка найденных позиций ошибок
    if sorted(error_positions) == sorted(error_powers):
        print(f"✓ Найдены правильные позиции ошибок: {sorted(error_powers)}")
    else:
        print(f"✗ Позиции ошибок не совпадают!")
        print(f"  Ожидалось: {sorted(error_powers)}")
        print(f"  Найдено:   {sorted(error_positions)}")


if __name__ == "__main__":
    main()
