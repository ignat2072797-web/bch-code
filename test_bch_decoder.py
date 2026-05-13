"""
Интеграционные тесты для декодера БЧХ.
"""
import pytest
from src.bch_decoder import BCHDecoder, create_standard_bch_decoder
from src.galois_field import GF2m


class TestBCHDecoder:
    """Тесты для декодера БЧХ."""

    def test_decoder_creation(self):
        """Тест создания декодера."""
        decoder = BCHDecoder(n=15, t=2, m=4)
        assert decoder.n == 15
        assert decoder.k == 7
        assert decoder.t == 2
        assert decoder.m == 4

    def test_standard_decoder_creation(self):
        """Тест создания стандартного декодера."""
        decoder = create_standard_bch_decoder(m=4, t=2)
        assert decoder.n == 15
        assert decoder.m == 4
        assert decoder.t == 2

    def test_no_errors(self):
        """Тест декодирования без ошибок."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Кодовое слово без ошибок (все нули - валидное кодовое слово)
        received = [0] * 15

        for algorithm in ['berlekamp-massey', 'euclidean', 'sugiyama']:
            decoded, num_errors = decoder.decode(received, algorithm=algorithm)
            assert decoded == received
            assert num_errors == 0

    def test_single_error_correction(self):
        """Тест исправления одной ошибки."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Исходное кодовое слово (все нули)
        codeword = [0] * 15

        # Добавляем ошибку в позицию 5
        received = codeword[:]
        received[5] = 1

        for algorithm in ['berlekamp-massey', 'euclidean', 'sugiyama']:
            decoded, num_errors = decoder.decode(received, algorithm=algorithm)
            assert decoded == codeword
            assert num_errors == 1

    def test_double_error_correction(self):
        """Тест исправления двух ошибок."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Исходное кодовое слово (все нули)
        codeword = [0] * 15

        # Добавляем ошибки в позиции 3 и 7
        received = codeword[:]
        received[3] = 1
        received[7] = 1

        for algorithm in ['berlekamp-massey', 'euclidean', 'sugiyama']:
            decoded, num_errors = decoder.decode(received, algorithm=algorithm)
            assert decoded == codeword
            assert num_errors == 2

    def test_error_at_beginning(self):
        """Тест исправления ошибки в начале."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        codeword = [0] * 15
        received = codeword[:]
        received[0] = 1

        decoded, num_errors = decoder.decode(received, algorithm='berlekamp-massey')
        assert decoded == codeword
        assert num_errors == 1

    def test_error_at_end(self):
        """Тест исправления ошибки в конце."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        codeword = [0] * 15
        received = codeword[:]
        received[14] = 1

        decoded, num_errors = decoder.decode(received, algorithm='berlekamp-massey')
        assert decoded == codeword
        assert num_errors == 1

    def test_invalid_codeword_length(self):
        """Тест с неправильной длиной кодового слова."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        with pytest.raises(ValueError):
            decoder.decode([0] * 10)

    def test_different_field_sizes(self):
        """Тест декодеров для разных размеров полей."""
        for m in [3, 4, 5]:
            n = 2**m - 1
            t = 1
            k = n - m * t

            decoder = BCHDecoder(n=n, t=t, m=m)

            # Тест без ошибок
            received = [0] * n
            decoded, num_errors = decoder.decode(received)
            assert num_errors == 0

            # Тест с одной ошибкой
            received[n // 2] = 1
            decoded, num_errors = decoder.decode(received)
            assert num_errors == 1
            assert decoded[n // 2] == 0

    def test_algorithms_consistency(self):
        """Тест согласованности разных алгоритмов."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Создаем кодовое слово с двумя ошибками
        codeword = [0] * 15
        received = codeword[:]
        received[2] = 1
        received[9] = 1

        # Декодируем всеми алгоритмами
        decoded_bm, errors_bm = decoder.decode(received, 'berlekamp-massey')
        decoded_eu, errors_eu = decoder.decode(received, 'euclidean')
        decoded_su, errors_su = decoder.decode(received, 'sugiyama')

        # Все алгоритмы должны дать одинаковый результат
        assert decoded_bm == decoded_eu == decoded_su
        assert errors_bm == errors_eu == errors_su
        assert decoded_bm == codeword

    def test_get_info(self):
        """Тест получения информации о декодере."""
        decoder = BCHDecoder(n=15, t=2, m=4)
        info = decoder.get_info()

        assert "BCH(15, 7, 2)" in info
        assert "GF(2^4)" in info
        assert "2 ошибок" in info


class TestSyndromeComputation:
    """Тесты для вычисления синдромов."""

    def test_zero_syndromes(self):
        """Тест вычисления синдромов для валидного кодового слова."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        codeword = [0] * 15
        syndromes = decoder._compute_syndromes(codeword)

        # Для валидного кодового слова все синдромы должны быть нулевыми
        assert all(s == 0 for s in syndromes)

    def test_nonzero_syndromes(self):
        """Тест вычисления синдромов для слова с ошибкой."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Слово с одной ошибкой
        received = [0] * 15
        received[5] = 1

        syndromes = decoder._compute_syndromes(received)

        # Хотя бы один синдром должен быть ненулевым
        assert any(s != 0 for s in syndromes)


class TestChienSearch:
    """Тесты для метода Ченя."""

    def test_chien_search_simple(self):
        """Тест метода Ченя для простого случая."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        # Более простой тест: проверяем, что метод Ченя находит хотя бы одну ошибку
        # для слова с реальной ошибкой
        from src.berlekamp_massey import berlekamp_massey

        # Создаем слово с ошибкой в позиции 5
        codeword = [0] * 15
        received = codeword[:]
        received[5] = 1

        # Вычисляем синдромы
        syndromes = decoder._compute_syndromes(received)

        # Находим Lambda с помощью алгоритма Берлекэмпа-Месси
        Lambda = berlekamp_massey(syndromes, decoder.field)

        # Применяем метод Ченя
        error_positions = decoder._chien_search(Lambda)

        # Проверяем, что нашли ровно одну ошибку в позиции 5
        assert len(error_positions) == 1
        assert 5 in error_positions


class TestRealWorldScenarios:
    """Тесты для реальных сценариев."""

    def test_multiple_random_errors(self):
        """Тест исправления множественных ошибок в разных позициях."""
        decoder = BCHDecoder(n=15, t=2, m=4)

        test_cases = [
            ([0, 5], 2),      # Ошибки в позициях 0 и 5
            ([1, 14], 2),     # Ошибки в позициях 1 и 14
            ([7, 10], 2),     # Ошибки в позициях 7 и 10
            ([3], 1),         # Одна ошибка в позиции 3
        ]

        for error_positions, expected_errors in test_cases:
            codeword = [0] * 15
            received = codeword[:]

            for pos in error_positions:
                received[pos] = 1

            decoded, num_errors = decoder.decode(received)
            assert decoded == codeword, f"Failed for error positions {error_positions}"
            assert num_errors == expected_errors

    def test_bch_7_4(self):
        """Тест для меньшего кода БЧХ(7, 4, 1)."""
        decoder = BCHDecoder(n=7, t=1, m=3)

        # Валидное кодовое слово
        codeword = [0] * 7

        # Одна ошибка
        received = codeword[:]
        received[3] = 1

        decoded, num_errors = decoder.decode(received)
        assert decoded == codeword
        assert num_errors == 1
