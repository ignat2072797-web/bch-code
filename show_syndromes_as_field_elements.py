"""
Вывод синдромов как элементов поля GF(2^4).

Показывает различные представления:
- Целое число
- Двоичное представление
- Степень примитивного элемента α
- Многочлен над GF(2)
"""
from src.bch_decoder import BCHDecoder
from src.galois_field import GF2m


def polynomial_to_vector(poly_powers, length):
    """Преобразование многочлена в вектор."""
    vector = [0] * length
    for power in poly_powers:
        if power < length:
            vector[power] = 1
    return vector


def int_to_polynomial_gf2(value, m):
    """Преобразование целого числа в многочлен над GF(2)."""
    if value == 0:
        return "0"

    terms = []
    for i in range(m-1, -1, -1):
        if value & (1 << i):
            if i == 0:
                terms.append("1")
            elif i == 1:
                terms.append("α")
            else:
                terms.append(f"α^{i}")

    return " + ".join(terms) if terms else "0"


def main():
    print("=" * 80)
    print("СИНДРОМЫ КАК ЭЛЕМЕНТЫ ПОЛЯ GF(2^4)")
    print("=" * 80)

    # Параметры
    n = 15
    k = 7
    t = 2
    m = 4

    # Создаем поле
    field = GF2m(m)

    print(f"\nПоле: GF(2^{m})")
    print(f"Примитивный многочлен: {field.primitive_poly}")
    print(f"  = x^4 + x + 1 (в двоичном: 10011)")
    print(f"Размер поля: {field.size} элементов")

    # Кодовое слово и ошибки
    codeword_powers = [14, 13, 11, 9, 8, 5, 1, 0]
    codeword = polynomial_to_vector(codeword_powers, n)

    error_powers = [13, 7]
    error_vector = polynomial_to_vector(error_powers, n)

    received = [(codeword[i] ^ error_vector[i]) for i in range(n)]

    # Создаем декодер
    decoder = BCHDecoder(n=n, t=t, m=m)

    # Вычисляем синдромы
    syndromes = decoder._compute_syndromes(received)

    print("\n" + "=" * 80)
    print("ТАБЛИЦА ПРЕДСТАВЛЕНИЙ СИНДРОМОВ")
    print("=" * 80)

    print("\n{:<10} {:<8} {:<10} {:<15} {:<20}".format(
        "Синдром", "Целое", "Двоичное", "Степень α", "Многочлен над GF(2)"
    ))
    print("-" * 80)

    for i, syndrome in enumerate(syndromes, 1):
        # Целое число
        int_val = syndrome

        # Двоичное представление
        binary = format(syndrome, f'0{m}b')

        # Степень α (если элемент ненулевой)
        if syndrome == 0:
            alpha_power = "0"
        else:
            power = field.log_table[syndrome]
            alpha_power = f"α^{power}" if power > 0 else "α^0 = 1"

        # Многочлен над GF(2)
        poly = int_to_polynomial_gf2(syndrome, m)

        print(f"S_{i:<8} {int_val:<8} {binary:<10} {alpha_power:<15} {poly:<20}")

    # Детальное представление каждого синдрома
    print("\n" + "=" * 80)
    print("ДЕТАЛЬНОЕ ПРЕДСТАВЛЕНИЕ КАЖДОГО СИНДРОМА")
    print("=" * 80)

    for i, syndrome in enumerate(syndromes, 1):
        print(f"\n{'-'*80}")
        print(f"S_{i} = {syndrome}")
        print(f"{'-'*80}")

        print(f"  Десятичное:     {syndrome}")
        print(f"  Шестнадцатеричное: 0x{syndrome:02X}")
        print(f"  Двоичное:       {format(syndrome, f'0{m}b')} = ({format(syndrome, f'0{m}b')[0]},{format(syndrome, f'0{m}b')[1]},{format(syndrome, f'0{m}b')[2]},{format(syndrome, f'0{m}b')[3]})")

        if syndrome == 0:
            print(f"  Степень α:      0 (нулевой элемент)")
            print(f"  Многочлен:      0")
        else:
            power = field.log_table[syndrome]
            print(f"  Степень α:      α^{power}")
            print(f"  Многочлен:      {int_to_polynomial_gf2(syndrome, m)}")

            # Проверка
            check = field.alpha_power(power)
            print(f"  Проверка:       α^{power} = {check} ✓" if check == syndrome else f"  Проверка:       α^{power} = {check} ✗")

    # Вектор синдромов как элементы поля
    print("\n" + "=" * 80)
    print("ВЕКТОР СИНДРОМОВ")
    print("=" * 80)

    print(f"\nКак целые числа:")
    print(f"  S = {syndromes}")

    print(f"\nКак степени α:")
    syndrome_powers = []
    for s in syndromes:
        if s == 0:
            syndrome_powers.append("0")
        else:
            syndrome_powers.append(f"α^{field.log_table[s]}")
    print(f"  S = [{', '.join(syndrome_powers)}]")

    print(f"\nКак многочлены над GF(2):")
    syndrome_polys = [int_to_polynomial_gf2(s, m) for s in syndromes]
    print(f"  S = [{', '.join(syndrome_polys)}]")

    # Многочлен синдромов
    print("\n" + "=" * 80)
    print("МНОГОЧЛЕН СИНДРОМОВ S(x)")
    print("=" * 80)

    print(f"\nS(x) = S_1 + S_2·x + S_3·x^2 + S_4·x^3")

    terms = []
    for i, s in enumerate(syndromes):
        if s != 0:
            if i == 0:
                terms.append(f"{s}")
            elif i == 1:
                terms.append(f"{s}x")
            else:
                terms.append(f"{s}x^{i}")

    print(f"S(x) = {' + '.join(terms)}")

    # Как степени α
    terms_alpha = []
    for i, s in enumerate(syndromes):
        if s != 0:
            power_str = f"α^{field.log_table[s]}" if s != 1 else "1"
            if i == 0:
                terms_alpha.append(f"{power_str}")
            elif i == 1:
                terms_alpha.append(f"{power_str}·x")
            else:
                terms_alpha.append(f"{power_str}·x^{i}")

    print(f"S(x) = {' + '.join(terms_alpha)}")

    # Таблица элементов поля для справки
    print("\n" + "=" * 80)
    print("СПРАВОЧНАЯ ТАБЛИЦА ЭЛЕМЕНТОВ GF(2^4)")
    print("=" * 80)
    print("\n{:<8} {:<8} {:<10} {:<20}".format("Степень", "Целое", "Двоичное", "Многочлен"))
    print("-" * 60)

    print(f"{'0':<8} {0:<8} {format(0, '04b'):<10} {'0':<20}")
    for i in range(field.size - 1):
        element = field.exp_table[i]
        binary = format(element, '04b')
        poly = int_to_polynomial_gf2(element, m)
        alpha_str = f"α^{i}" if i > 0 else "1"
        print(f"{alpha_str:<8} {element:<8} {binary:<10} {poly:<20}")


if __name__ == "__main__":
    main()
