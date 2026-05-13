"""
Тест для конкретного кодового слова и вектора ошибок.

Дано:
- c(x) = x^14 + x^13 + x^11 + x^9 + x^8 + x^5 + x + 1 (кодовое слово)
- e(x) = x^7 + x^13 (вектор ошибок)
- r(x) = c(x) + e(x) (принятое слово)
"""
from src.bch_decoder import BCHDecoder


def polynomial_to_vector(poly_powers, length):
    """
    Преобразование многочлена в вектор.

    Args:
        poly_powers: список степеней с коэффициентом 1
        length: длина вектора

    Returns:
        список из 0 и 1
    """
    vector = [0] * length
    for power in poly_powers:
        if power < length:
            vector[power] = 1
    return vector


def vector_to_polynomial(vector):
    """Преобразование вектора в представление многочлена."""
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


def main():
    print("=" * 70)
    print("ДЕКОДИРОВАНИЕ КОНКРЕТНОГО СЛУЧАЯ")
    print("=" * 70)

    # Параметры кода БЧХ(15, 7, 2)
    n = 15
    k = 7
    t = 2
    m = 4

    # Кодовое слово: c(x) = x^14 + x^13 + x^11 + x^9 + x^8 + x^5 + x + 1
    codeword_powers = [14, 13, 11, 9, 8, 5, 1, 0]
    codeword = polynomial_to_vector(codeword_powers, n)

    # Вектор ошибок: e(x) = x^7 + x^13
    error_powers = [13, 7]
    error_vector = polynomial_to_vector(error_powers, n)

    # Принятое слово: r(x) = c(x) + e(x) (в GF(2) это XOR)
    received = [(codeword[i] ^ error_vector[i]) for i in range(n)]

    print("\nДанные:")
    print(f"  Длина кода: n = {n}")
    print(f"  Информационных бит: k = {k}")
    print(f"  Исправляемых ошибок: t = {t}")
    print(f"  Поле: GF(2^{m})")

    print("\nКодовое слово c(x):")
    print(f"  Многочлен: {vector_to_polynomial(codeword)}")
    print(f"  Вектор:    {codeword}")

    print("\nВектор ошибок e(x):")
    print(f"  Многочлен: {vector_to_polynomial(error_vector)}")
    print(f"  Вектор:    {error_vector}")
    print(f"  Позиции ошибок: {error_powers}")

    print("\nПринятое слово r(x) = c(x) + e(x):")
    print(f"  Многочлен: {vector_to_polynomial(received)}")
    print(f"  Вектор:    {received}")

    # Создание декодера
    decoder = BCHDecoder(n=n, t=t, m=m)

    # Декодирование всеми тремя алгоритмами
    algorithms = ['berlekamp-massey', 'euclidean', 'sugiyama']

    print("\n" + "=" * 70)
    print("РЕЗУЛЬТАТЫ ДЕКОДИРОВАНИЯ")
    print("=" * 70)

    for alg in algorithms:
        print(f"\n{alg.upper()}:")
        print("-" * 70)

        try:
            decoded, num_errors = decoder.decode(received, algorithm=alg)

            print(f"  Найдено ошибок: {num_errors}")

            # Находим позиции ошибок
            found_errors = [i for i in range(n) if received[i] != decoded[i]]
            print(f"  Позиции ошибок: {found_errors}")

            print(f"  Декодированное слово:")
            print(f"    Многочлен: {vector_to_polynomial(decoded)}")
            print(f"    Вектор:    {decoded}")

            # Проверка
            if decoded == codeword:
                print(f"  ✓ УСПЕХ! Декодирование корректное")
            else:
                print(f"  ✗ ОШИБКА! Декодированное слово не совпадает с исходным")
                print(f"    Ожидалось: {codeword}")
                print(f"    Получено:  {decoded}")

            # Проверка найденных позиций
            if sorted(found_errors) == sorted(error_powers):
                print(f"  ✓ Найдены правильные позиции ошибок")
            else:
                print(f"  ✗ Позиции ошибок не совпадают")
                print(f"    Ожидалось: {sorted(error_powers)}")
                print(f"    Найдено:   {sorted(found_errors)}")

        except Exception as e:
            print(f"  ✗ ОШИБКА при декодировании: {e}")

    # Детальная информация о синдромах
    print("\n" + "=" * 70)
    print("ДЕТАЛЬНАЯ ИНФОРМАЦИЯ")
    print("=" * 70)

    syndromes = decoder._compute_syndromes(received)
    print(f"\nСиндромы:")
    for i, s in enumerate(syndromes, 1):
        print(f"  S_{i} = {s} (0x{s:x})")

    # Проверяем, что это валидное кодовое слово
    codeword_syndromes = decoder._compute_syndromes(codeword)
    print(f"\nСиндромы исходного кодового слова:")
    all_zero = all(s == 0 for s in codeword_syndromes)
    if all_zero:
        print(f"  ✓ Все синдромы = 0 (валидное кодовое слово)")
    else:
        print(f"  ✗ Не все синдромы нулевые!")
        for i, s in enumerate(codeword_syndromes, 1):
            if s != 0:
                print(f"    S_{i} = {s} (0x{s:x})")


if __name__ == "__main__":
    main()
