"""
Проверка того, что все три алгоритма выдают одинаковые результаты.
"""
import random
from src.bch_decoder import BCHDecoder
from src.berlekamp_massey import berlekamp_massey, compute_syndromes
from src.euclidean import euclidean_algorithm, sugiyama_algorithm


def compare_lambda_polynomials(Lambda1, Lambda2, Lambda3):
    """Сравнение многочленов локаторов ошибок."""
    # Многочлены должны быть одинаковыми (или пропорциональными)
    return (Lambda1.coeffs == Lambda2.coeffs == Lambda3.coeffs)


def test_single_case(decoder, codeword, error_positions, test_name):
    """Тест одного случая для всех алгоритмов."""
    print(f"\n{test_name}:")
    print(f"  Позиции ошибок: {error_positions}")

    # Создаем принятое слово с ошибками
    received = codeword[:]
    for pos in error_positions:
        received[pos] = 1

    # Вычисляем синдромы
    syndromes = decoder._compute_syndromes(received)
    print(f"  Синдромы: {[hex(s) for s in syndromes[:4]]}...")

    # Применяем все три алгоритма
    Lambda_bm = berlekamp_massey(syndromes, decoder.field)
    Lambda_eu, Omega_eu = euclidean_algorithm(syndromes, decoder.field, decoder.t)
    Lambda_su, Omega_su = sugiyama_algorithm(syndromes, decoder.field, decoder.t)

    print(f"\n  Берлекэмп-Месси: {Lambda_bm.coeffs}")
    print(f"  Евклид:          {Lambda_eu.coeffs}")
    print(f"  Сугияма:         {Lambda_su.coeffs}")

    # Проверяем, что все нашли одинаковое количество ошибок
    errors_bm = decoder._chien_search(Lambda_bm)
    errors_eu = decoder._chien_search(Lambda_eu)
    errors_su = decoder._chien_search(Lambda_su)

    print(f"\n  Найденные позиции:")
    print(f"    Берлекэмп-Месси: {sorted(errors_bm)}")
    print(f"    Евклид:          {sorted(errors_eu)}")
    print(f"    Сугияма:         {sorted(errors_su)}")

    # Проверка
    positions_match = (sorted(errors_bm) == sorted(errors_eu) == sorted(errors_su))
    correct_positions = (sorted(errors_bm) == sorted(error_positions))

    if positions_match and correct_positions:
        print(f"  ✓ Все алгоритмы нашли правильные позиции ошибок")
        return True
    else:
        print(f"  ✗ ОШИБКА: позиции не совпадают!")
        return False


def main():
    print("=" * 70)
    print("ПРОВЕРКА СОГЛАСОВАННОСТИ АЛГОРИТМОВ ДЕКОДИРОВАНИЯ")
    print("=" * 70)

    decoder = BCHDecoder(n=15, t=2, m=4)
    codeword = [0] * 15

    # Набор тестовых случаев
    test_cases = [
        ("Одна ошибка в позиции 0", [0]),
        ("Одна ошибка в позиции 5", [5]),
        ("Одна ошибка в позиции 14", [14]),
        ("Две ошибки в позициях 3, 10", [3, 10]),
        ("Две ошибки в позициях 0, 14", [0, 14]),
        ("Две ошибки в позициях 1, 8", [1, 8]),
        ("Две ошибки в позициях 7, 12", [7, 12]),
    ]

    success_count = 0
    for test_name, error_pos in test_cases:
        if test_single_case(decoder, codeword, error_pos, test_name):
            success_count += 1

    # Случайные тесты
    print("\n" + "=" * 70)
    print("СЛУЧАЙНЫЕ ТЕСТЫ")
    print("=" * 70)

    random.seed(42)
    num_random_tests = 20

    for i in range(num_random_tests):
        num_errors = random.randint(1, 2)
        error_positions = sorted(random.sample(range(15), num_errors))

        if test_single_case(decoder, codeword, error_positions,
                          f"Случайный тест {i+1}"):
            success_count += 1

    # Итоги
    total_tests = len(test_cases) + num_random_tests
    print("\n" + "=" * 70)
    print("ИТОГИ")
    print("=" * 70)
    print(f"Всего тестов: {total_tests}")
    print(f"Успешно: {success_count}")
    print(f"Неудачно: {total_tests - success_count}")
    print(f"Процент успеха: {success_count/total_tests*100:.1f}%")

    if success_count == total_tests:
        print("\n✓ ВСЕ АЛГОРИТМЫ РАБОТАЮТ СОГЛАСОВАННО!")
    else:
        print("\n✗ ОБНАРУЖЕНЫ НЕСООТВЕТСТВИЯ!")

    # Дополнительный тест: сравнение полного декодирования
    print("\n" + "=" * 70)
    print("СРАВНЕНИЕ ПОЛНОГО ДЕКОДИРОВАНИЯ")
    print("=" * 70)

    algorithms = ['berlekamp-massey', 'euclidean', 'sugiyama']

    for i in range(10):
        num_errors = random.randint(0, 2)
        error_positions = sorted(random.sample(range(15), num_errors))

        received = codeword[:]
        for pos in error_positions:
            received[pos] = 1

        results = {}
        for alg in algorithms:
            decoded, num_found = decoder.decode(received, algorithm=alg)
            results[alg] = (decoded, num_found)

        # Проверяем, что все дали одинаковый результат
        all_same = (results['berlekamp-massey'] == results['euclidean'] ==
                   results['sugiyama'])

        status = "✓" if all_same else "✗"
        print(f"Тест {i+1}: {num_errors} ошибок - {status}")

        if not all_same:
            print(f"  BM: {results['berlekamp-massey']}")
            print(f"  EU: {results['euclidean']}")
            print(f"  SU: {results['sugiyama']}")


if __name__ == "__main__":
    main()
