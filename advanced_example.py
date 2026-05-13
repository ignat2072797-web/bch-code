"""
Продвинутые примеры использования декодера БЧХ.

Включает сравнение алгоритмов и тестирование на разных кодах.
"""
import random
from src.bch_decoder import BCHDecoder


def test_error_patterns():
    """Тест различных паттернов ошибок."""
    print("=" * 70)
    print("Тестирование различных паттернов ошибок")
    print("=" * 70)

    decoder = BCHDecoder(n=15, t=2, m=4)
    codeword = [0] * 15

    patterns = [
        ("Одиночные ошибки", [[i] for i in range(15)]),
        ("Двойные смежные ошибки", [[i, i+1] for i in range(14)]),
        ("Двойные раздельные ошибки", [[0, 7], [1, 8], [2, 14], [5, 12]]),
    ]

    for pattern_name, error_lists in patterns:
        print(f"\n{pattern_name}:")
        success_count = 0
        total = len(error_lists)

        for error_pos in error_lists:
            received = codeword[:]
            for pos in error_pos:
                received[pos] = 1

            try:
                decoded, num_errors = decoder.decode(received, algorithm='berlekamp-massey')
                if decoded == codeword and num_errors == len(error_pos):
                    success_count += 1
            except Exception:
                pass

        print(f"  Успешно: {success_count}/{total} ({success_count/total*100:.1f}%)")


def compare_algorithms_performance():
    """Сравнение производительности алгоритмов."""
    print("\n" + "=" * 70)
    print("Сравнение алгоритмов Берлекэмпа-Месси, Евклида и Сугиямы")
    print("=" * 70)

    decoder = BCHDecoder(n=15, t=2, m=4)
    codeword = [0] * 15

    algorithms = ['berlekamp-massey', 'euclidean', 'sugiyama']
    test_cases = 100
    results = {alg: {'success': 0, 'errors': []} for alg in algorithms}

    random.seed(42)

    for _ in range(test_cases):
        # Создаем случайные ошибки (1 или 2)
        num_errors = random.randint(0, 2)
        error_positions = random.sample(range(15), num_errors)

        received = codeword[:]
        for pos in error_positions:
            received[pos] = 1

        for alg in algorithms:
            try:
                decoded, found_errors = decoder.decode(received, algorithm=alg)
                if decoded == codeword:
                    results[alg]['success'] += 1
            except Exception as e:
                results[alg]['errors'].append(str(e))

    print(f"\nРезультаты {test_cases} тестов:")
    for alg in algorithms:
        success_rate = results[alg]['success'] / test_cases * 100
        print(f"  {alg:20s}: {results[alg]['success']:3d} успешных ({success_rate:.1f}%)")


def demonstrate_field_sizes():
    """Демонстрация работы с разными размерами полей."""
    print("\n" + "=" * 70)
    print("Декодирование для различных размеров полей")
    print("=" * 70)

    configs = [
        (7, 4, 1, 3),     # Самый маленький
        (15, 7, 2, 4),    # Средний
        (31, 16, 3, 5),   # Более мощный
        (63, 45, 3, 6),   # Большой
    ]

    for n, k, t, m in configs:
        print(f"\nКод БЧХ({n}, {k}, {t}) над GF(2^{m}):")
        print(f"  Корректирующая способность: {t} ошибок")
        print(f"  Скорость кода: {k/n:.3f}")
        print(f"  Избыточность: {n-k} проверочных битов")

        decoder = BCHDecoder(n=n, t=t, m=m)
        codeword = [0] * n

        # Тест с максимальным числом ошибок
        received = codeword[:]
        error_positions = list(range(t))  # Первые t позиций
        for pos in error_positions:
            received[pos] = 1

        try:
            decoded, num_errors = decoder.decode(received)
            success = "✓" if decoded == codeword else "✗"
            print(f"  Тест с {t} ошибками: {num_errors} исправлено {success}")
        except Exception as e:
            print(f"  Тест с {t} ошибками: Ошибка - {e}")


def test_boundary_conditions():
    """Тест граничных условий."""
    print("\n" + "=" * 70)
    print("Тестирование граничных условий")
    print("=" * 70)

    decoder = BCHDecoder(n=15, t=2, m=4)
    codeword = [0] * 15

    test_cases = [
        ("Нет ошибок", []),
        ("Ошибка в первой позиции", [0]),
        ("Ошибка в последней позиции", [14]),
        ("Две ошибки на краях", [0, 14]),
        ("Максимум ошибок (t=2)", [5, 10]),
    ]

    for test_name, error_pos in test_cases:
        received = codeword[:]
        for pos in error_pos:
            received[pos] = 1

        try:
            decoded, num_errors = decoder.decode(received)
            success = "✓" if decoded == codeword else "✗"
            print(f"  {test_name:35s}: {num_errors} ошибок исправлено {success}")
        except Exception as e:
            print(f"  {test_name:35s}: Ошибка - {e}")


def demonstrate_syndrome_computation():
    """Демонстрация вычисления синдромов."""
    print("\n" + "=" * 70)
    print("Вычисление синдромов")
    print("=" * 70)

    decoder = BCHDecoder(n=15, t=2, m=4)

    test_cases = [
        ("Валидное кодовое слово", [0] * 15),
        ("Одна ошибка в позиции 5", [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        ("Две ошибки в позициях 3 и 10", [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0]),
    ]

    for description, received in test_cases:
        syndromes = decoder._compute_syndromes(received)
        all_zero = all(s == 0 for s in syndromes)
        print(f"\n{description}:")
        print(f"  Все синдромы нулевые: {all_zero}")
        if not all_zero:
            print(f"  Синдромы (в hex): {[hex(s) for s in syndromes[:4]]}...")


def main():
    """Запуск всех продвинутых примеров."""
    print("\n" + "=" * 70)
    print("ПРОДВИНУТЫЕ ПРИМЕРЫ ДЕКОДЕРА БЧХ")
    print("=" * 70 + "\n")

    test_error_patterns()
    compare_algorithms_performance()
    demonstrate_field_sizes()
    test_boundary_conditions()
    demonstrate_syndrome_computation()

    print("\n" + "=" * 70)
    print("Все продвинутые примеры выполнены!")
    print("=" * 70 + "\n")


if __name__ == "__main__":
    main()
