-- Lock the IntelliForm app tables to the server.
-- The Supabase publishable key ships in public pages (supplier portal, web app), so
-- tables without row-level security are readable and writable by anyone holding it.
-- The API now uses the service-role key (SUPABASE_SERVICE_ROLE_KEY), which bypasses RLS.
-- Run after deploying the backend change. Safe to re-run.

do $$
declare t text;
begin
  foreach t in array array['intelliform_projects', 'intelliform_feedback',
                           'intelliform_pilot_bookings', 'intelliform_user_usage', 'memory_events']
  loop
    if to_regclass('public.' || t) is not null then
      execute format('alter table public.%I enable row level security', t);
      execute format('grant all on public.%I to service_role', t);
      execute format('revoke all on public.%I from anon', t);
    end if;
  end loop;
end $$;
