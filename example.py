"""
Пример использования декодера БЧХ.
"""
from src.bch_decoder import BCHDecoder, create_standard_bch_decoder


def main():
    print("=" * 60)
    print("Демонстрация работы декодера БЧХ")
    print("=" * 60)

    # Создание декодера БЧХ(15, 7, 2) над GF(2^4)
    print("\nСоздание декодера БЧХ(15, 7, 2)...")
    decoder = BCHDecoder(n=15, t=5, m=5)
    print(decoder.get_info())

    # Пример 1: Декодирование без ошибок
    print("\n" + "=" * 60)
    print("Пример 1: Кодовое слово без ошибок")
    print("=" * 60)
    codeword = [1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1]
    
    print(f"Исходное кодовое слово: {codeword}")

    decoded, num_errors = decoder.decode(codeword, algorithm='berlekamp-massey')
    print(f"Декодированное слово:   {decoded}")
    print(f"Количество исправленных ошибок: {num_errors}")
    print([i for i in range(15, 0, -1) if decoded[15 - i] != codeword[15 - i]])

    # # Пример 2: Одна ошибка
    # print("\n" + "=" * 60)
    # print("Пример 2: Одна ошибка в позиции 5")
    # print("=" * 60)
    # received = codeword[:]
    # received[5] = 1
    # print(f"Принятое слово:         {received}")
    # print(f"Позиция ошибки: 5")

    # decoded, num_errors = decoder.decode(received, algorithm='berlekamp-massey')
    # print(f"Декодированное слово:   {decoded}")
    # print(f"Количество исправленных ошибок: {num_errors}")
    # print(f"Декодирование успешно: {decoded == codeword}")

    # # Пример 3: Две ошибки
    # print("\n" + "=" * 60)
    # print("Пример 3: Две ошибки в позициях 3 и 10")
    # print("=" * 60)
    # received = codeword[:]
    # received[3] = 1
    # received[10] = 1
    # print(f"Принятое слово:         {received}")
    # print(f"Позиции ошибок: 3, 10")

    # decoded, num_errors = decoder.decode(received, algorithm='berlekamp-massey')
    # print(f"Декодированное слово:   {decoded}")
    # print(f"Количество исправленных ошибок: {num_errors}")
    # print(f"Декодирование успешно: {decoded == codeword}")

    # # Пример 4: Сравнение алгоритмов
    # print("\n" + "=" * 60)
    # print("Пример 4: Сравнение алгоритмов декодирования")
    # print("=" * 60)
    # received = codeword[:]
    # received[1] = 1
    # received[8] = 1
    # print(f"Принятое слово: {received}")
    # print(f"Позиции ошибок: 1, 8")

    # algorithms = ['berlekamp-massey', 'euclidean', 'sugiyama']
    # print("\nРезультаты декодирования:")

    # for alg in algorithms:
    #     decoded, num_errors = decoder.decode(received, algorithm=alg)
    #     success = "✓" if decoded == codeword else "✗"
    #     print(f"  {alg:20s}: {num_errors} ошибок исправлено {success}")

    # # Пример 5: Разные коды БЧХ
    # print("\n" + "=" * 60)
    # print("Пример 5: Декодирование для разных кодов БЧХ")
    # print("=" * 60)

    # test_configs = [
    #     (7, 4, 1, 3),    # БЧХ(7, 4, 1) над GF(2^3)
    #     (15, 11, 1, 4),  # БЧХ(15, 11, 1) над GF(2^4)
    #     (31, 21, 2, 5),  # БЧХ(31, 21, 2) над GF(2^5)
    # ]

    # for n, k, t, m in test_configs:
    #     decoder = BCHDecoder(n=n, k=k, t=t, m=m)
    #     print(f"\nКод БЧХ({n}, {k}, {t}) над GF(2^{m}):")

    #     # Создаем слово с одной ошибкой
    #     codeword = [0] * n
    #     received = codeword[:]
    #     received[n // 2] = 1

    #     try:
    #         decoded, num_errors = decoder.decode(received)
    #         success = "✓" if decoded == codeword else "✗"
    #         print(f"  Ошибка в позиции {n // 2}: {num_errors} ошибок исправлено {success}")
    #     except Exception as e:
    #         print(f"  Ошибка декодирования: {e}")

    # # Пример 6: Создание стандартного декодера
    # print("\n" + "=" * 60)
    # print("Пример 6: Стандартный декодер БЧХ")
    # print("=" * 60)

    # decoder = create_standard_bch_decoder(m=4, t=2)
    # print(decoder.get_info())

    # codeword = [0] * decoder.n
    # received = codeword[:]
    # received[7] = 1

    # decoded, num_errors = decoder.decode(received)
    # print(f"Исправлено ошибок: {num_errors}")
    # print(f"Декодирование успешно: {decoded == codeword}")

    # print("\n" + "=" * 60)
    # print("Демонстрация завершена!")
    # print("=" * 60)


if __name__ == "__main__":
    main()
