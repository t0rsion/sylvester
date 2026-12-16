"""Resource budgets for saved records and byte inputs."""

import pytest
import sylvester


def test_prime_record_verification_applies_memory_limit(prime_ring):
    ideal = prime_ring.ideal([prime_ring.gens[0]])
    certified = ideal.groebner_basis_certified()
    record = sylvester.ResultEnvelope.from_certified(ideal, certified)

    with pytest.raises(sylvester.MemoryLimitExceeded):
        record.verify_prime(memory_limit=1)


def test_rational_record_verification_applies_memory_limit(rational_ring):
    ideal = rational_ring.ideal([rational_ring.gens[0]])
    certified = ideal.groebner_basis_certified()
    record = sylvester.ResultEnvelope.from_certified_rational(ideal, certified)

    with pytest.raises(sylvester.MemoryLimitExceeded):
        record.verify_rational(memory_limit=1)


class CountingSequence(list):
    """A sequence that records iteration before yielding zero bytes."""

    def __init__(self):
        super().__init__()
        self.read = 0

    def __len__(self):
        return 10_000

    def __iter__(self):
        for _ in range(10_000):
            self.read += 1
            yield 0


def test_sequence_snapshot_honors_timeout():
    data = CountingSequence()

    with pytest.raises(sylvester.Timeout):
        sylvester.ResultEnvelope.from_json(data, timeout=0)
    assert data.read == 0


def test_memoryview_is_accepted_for_json(prime_ring):
    ideal = prime_ring.ideal([prime_ring.gens[0]])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())
    data = record.to_json()

    loaded = sylvester.ResultEnvelope.from_json(memoryview(data))
    assert loaded.to_json() == data


def test_json_memory_limit_matches_reader_estimate(prime_ring):
    ideal = prime_ring.ideal([prime_ring.gens[0]])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())
    data = record.to_json()

    loaded = sylvester.ResultEnvelope.from_json(data, memory_limit=len(data) * 16)
    assert loaded.to_json() == data
