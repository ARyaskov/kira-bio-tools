use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub fn assign_workers(costs: &[u64], workers: usize) -> Vec<usize> {
    let slots = workers.min(costs.len());
    if slots <= 1 {
        return vec![0; costs.len()];
    }

    let mut loads = vec![0u128; slots];
    for (id, &cost) in costs.iter().enumerate() {
        loads[id % slots] += u128::from(cost.max(1));
    }
    let round_robin_max = loads.into_iter().max().unwrap_or_default();

    let mut order: Vec<_> = (0..costs.len()).collect();
    order.sort_unstable_by_key(|&id| (Reverse(costs[id]), id));
    let mut available: BinaryHeap<_> = (0..slots).map(|worker| Reverse((0u128, worker))).collect();
    let mut assigned = vec![0; costs.len()];
    let mut max_load = 0;
    for task in order {
        let mut min = available.peek_mut().unwrap();
        let Reverse((load, worker)) = *min;
        let total = load + u128::from(costs[task].max(1));
        max_load = max_load.max(total);
        assigned[task] = worker;
        *min = Reverse((total, worker));
    }
    if max_load >= round_robin_max {
        return (0..costs.len()).map(|task| task % slots).collect();
    }
    assigned
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn greater_read_counts_are_spread_across_workers() {
        assert_eq!(assign_workers(&[12, 1, 11, 1], 2), [0, 1, 1, 0]);
        assert_eq!(assign_workers(&[3, 3, 3, 3], 2), [0, 1, 0, 1]);
        assert_eq!(assign_workers(&[12, 1], 5), [0, 1]);
        assert_eq!(assign_workers(&[12, 1], 1), [0, 0]);
    }
}
