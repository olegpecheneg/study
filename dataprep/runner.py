"""Search utility retained for existing CSV exports. See dataprep.report for run processing."""
import logging
from typing import List, Dict
import pandas as pd

logger = logging.getLogger(__name__)


def find_points_by_sequence(search_file: str, search_sequence: str, case_sensitive: bool = False) -> List[Dict]:
    if not case_sensitive:
        search_sequence = search_sequence.upper()
    try:
        df = pd.read_csv(search_file)
        results = []
        for _, row in df.iterrows():
            for window_num in range(1, 7):
                window_seq = str(row.get(f'window{window_num}', ''))
                if not case_sensitive:
                    window_seq = window_seq.upper()
                if search_sequence in window_seq:
                    results.append({
                        'point_index': row.get('point_index'),
                        'construct_id': row.get('construct_id'),
                        'ref_energy': row.get('ref_energy'),
                        'alt_energy': row.get('alt_energy'),
                        'snp': row.get('snp'),
                        'window_found': f'window{window_num}',
                        'sequence_found': window_seq
                    })
                    break
        return results
    except Exception as e:
        logger.error(f"Ошибка поиска в файле {search_file}: {e}")
        return []


def search_sequences_wrapper():
    import argparse
    parser = argparse.ArgumentParser(description='Поиск точек по последовательности')
    parser.add_argument('search_file', help='CSV файл с данными для поиска')
    parser.add_argument('sequence', help='Последовательность для поиска')
    parser.add_argument('--case-sensitive', action='store_true', help='Поиск с учетом регистра')
    args = parser.parse_args()
    results = find_points_by_sequence(args.search_file, args.sequence, args.case_sensitive)
    if results:
        print(f"Найдено {len(results)} точек с последовательностью '{args.sequence}':")
        for result in results:
            print(f"  Точка {result['point_index']}: {result['construct_id']}")
            print(f"    Энергии: Ref={result['ref_energy']:.2f}, Alt={result['alt_energy']:.2f}")
            print(f"    Найдено в: {result['window_found']}")
            print(f"    SNP: {result['snp']}")
            print()
    else:
        print(f"Последовательность '{args.sequence}' не найдена")


if __name__ == "__main__":
    search_sequences_wrapper()
