#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CostConfig {
    pub mixing_unit_cost: f64,
    pub reactant_cost: f64,
    pub storage_unit_cost: f64,
}

impl CostConfig {
    pub fn new(mixing_unit_cost: f64, reactant_cost: f64, storage_unit_cost: f64) -> Self {
        Self {
            mixing_unit_cost,
            reactant_cost,
            storage_unit_cost,
        }
    }
}

impl Default for CostConfig {
    fn default() -> Self {
        Self {
            mixing_unit_cost: 1.0,
            reactant_cost: 0.0,
            storage_unit_cost: 3.0,
        }
    }
}
