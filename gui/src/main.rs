mod commands;

pub fn run() {
    tauri::Builder::default()
        .manage(commands::JobRegistry::default())
        .invoke_handler(tauri::generate_handler![
            commands::default_engines,
            commands::resolve_engines_checked,
            commands::three_d_engines,
            commands::coupled_engines,
            commands::all_engines,
            commands::run_engine_text,
            commands::case_templates,
            commands::run_case,
            commands::run_case_text,
            commands::run_case_texts,
            commands::validate_case,
            commands::run_transient_text,
            commands::run_transient_texts,
            commands::run_nodal_texts,
            commands::run_pvt_text,
            commands::beggs_brill_boundaries,
            commands::start_case,
            commands::poll_job,
            commands::stop_job,
            commands::read_text_file,
            commands::write_text_file,
            commands::list_vtu_series,
            commands::mpi_status,
            commands::start_mpi_case,
        ])
        .run(tauri::generate_context!())
        .expect("failed to run ChuanFlow GUI");
}

fn main() {
    run();
}
